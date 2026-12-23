"""Optional analyses of paired measurements, gene sets and local genome tracks."""

import json
import re
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.stats import ttest_1samp, false_discovery_control, spearmanr
from .biology import enrich
from . import __version__

PANELS = dict(
    volcano="differential",
    dot="enrichment",
    scatter="joint",
    cluster="joint",
    browser="browser",
    profile="profile",
    hic="hic",
)


def register(subs):
    p = subs.add_parser("omics", help="Optional molecular analyses and figures")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument(
        "--analyses",
        required=True,
        help="Comma-separated: differential,enrichment,joint,profile,browser,hic",
    )
    p.add_argument(
        "--plots",
        default="none",
        help="none, all applicable, or comma-separated: " + ",".join(PANELS),
    )
    p.add_argument("--formats", default="pdf", help="Comma-separated pdf,png,svg")
    group = p.add_mutually_exclusive_group()
    group.add_argument("--effects", type=Path, help="CSV gene,layer,effect,p")
    group.add_argument(
        "--paired",
        type=Path,
        help="CSV gene,layer,donor,before,after on analysis scale",
    )
    p.add_argument("--sets", type=Path, help="CSV module,gene")
    p.add_argument("--alpha", type=float, default=0.05)
    p.add_argument("--top", type=int, default=20)
    p.add_argument("--track", action="append", default=[], metavar="LABEL=FILE.bw")
    p.add_argument(
        "--sites", type=Path, help="CSV gene,chrom,tss,strand (zero-based TSS)"
    )
    p.add_argument("--flank", type=int, default=2000)
    p.add_argument("--bins", type=int, default=80)
    p.add_argument("--region", help="Zero-based half-open chr:start-end")
    p.add_argument("--assembly", help="Genome build shared by all positional inputs")
    p.add_argument("--hic", type=Path, help="Local .hic file")
    p.add_argument("--resolution", type=int, default=5000)
    p.add_argument(
        "--normalization",
        default="NONE",
        help="NONE for raw counts, or a stored normalization such as KR",
    )


def read(path, keys, unique):
    if not path:
        raise ValueError("Missing input with fields " + keys)
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    cols = keys.split()
    if df.empty or not set(cols) <= set(df):
        raise ValueError("Require " + keys)
    df = df[cols].apply(lambda s: s.str.strip())
    if df.eq("").any().any() or df.duplicated(unique.split()).any():
        raise ValueError("Blank values or duplicate " + unique)
    return df


def numeric(df, cols):
    for c in cols.split():
        df[c] = pd.to_numeric(df[c], errors="raise")
        if not np.isfinite(df[c]).all():
            raise ValueError("Non-finite " + c)


def effects(a):
    if a.paired:
        df = read(a.paired, "gene layer donor before after", "gene layer donor")
        numeric(df, "before after")
        df["delta"] = df.after - df.before
        groups = df.groupby(["layer", "gene"], sort=False).delta
        rows = []
        for (layer, gene), d in groups:
            if len(d) < 3 or d.std() == 0:
                raise ValueError(
                    f"Need ≥3 pairs and varying differences for {layer}/{gene}"
                )
            rows.append([gene, layer, len(d), d.mean(), ttest_1samp(d, 0).pvalue])
        df = pd.DataFrame(rows, columns=["gene", "layer", "n", "effect", "p"])
    else:
        df = read(a.effects, "gene layer effect p", "gene layer")
        numeric(df, "effect p")
    if not df.p.between(0, 1).all():
        raise ValueError("Invalid P value")
    df["q"] = false_discovery_control(df.p)
    return df


def molecular(a, out, steps):
    df = effects(a)
    df.to_csv(out / "effects.csv", index=False)
    sets = (
        read(a.sets, "module gene", "module gene")
        if a.sets or "enrichment" in steps
        else None
    )
    if "enrichment" in steps:
        ev = pd.concat(
            [
                pd.DataFrame(
                    dict(
                        modality=df.layer,
                        contrast=name,
                        gene=df.gene,
                        hit=((df.q <= a.alpha) & (df.effect * sign > 0)).astype(int),
                    )
                )
                for sign, name in [(1, "up"), (-1, "down")]
            ]
        )
        enrich(sets, ev).to_csv(out / "enrichment.csv", index=False)
    if "joint" not in steps:
        return
    layers = list(df.layer.unique())
    if len(layers) < 2:
        raise ValueError("Joint analysis requires at least two layers")
    x = df.pivot(index="gene", columns="layer", values="effect")[layers].dropna()
    if len(x) < 3:
        raise ValueError("Need ≥3 complete genes")
    if x.nunique().min() < 2:
        raise ValueError("Constant layer on shared genes")
    q = df.pivot(index="gene", columns="layer", values="q").loc[x.index, layers]
    stats = []
    for j, y in enumerate(layers):
        for z in layers[:j]:
            stats.append([z, y, len(x), spearmanr(x[z], x[y]).statistic])
    pd.DataFrame(stats, columns=["x", "y", "n", "spearman"]).to_csv(
        out / "correlations.csv", index=False
    )
    # A layer is an independent contrast label, not necessarily an independent sample.
    pos = (x > 0).sum(axis=1)
    neg = (x < 0).sum(axis=1)
    results = pd.DataFrame(
        dict(
            positive=pos,
            negative=neg,
            supported=(q <= a.alpha).sum(axis=1),
            concordant=(pos == len(layers)) | (neg == len(layers)),
            max_q=q.max(axis=1),
        )
    )
    results = results.join(x.add_prefix("effect_")).join(q.add_prefix("q_"))
    if sets is not None:
        results["sets"] = sets.groupby("gene").module.agg(" | ".join)
    results = results.sort_values(
        ["concordant", "supported", "max_q"], ascending=[False, False, True]
    )
    results.to_csv(out / "joint.csv")
    candidates = results if sets is None else results[results.sets.notna()]
    if len(candidates) < 2:
        raise ValueError("Need ≥2 shared genes for clustering in selected sets")
    selected = candidates.index[: a.top]
    vals = ((x - x.mean()) / x.std()).loc[selected]
    order = leaves_list(linkage(vals, method="average", metric="euclidean"))
    vals.iloc[order].to_csv(out / "cluster.csv")


def region(a):
    m = re.fullmatch(r"([^:\s]+):(\d+)-(\d+)", a.region or "")
    if not m or int(m[2]) >= int(m[3]):
        raise ValueError("Require --region chr:start-end")
    return m[1], int(m[2]), int(m[3])


def contact(a, out):
    if not a.hic or not a.hic.is_file():
        raise ValueError("Provide a local --hic file")
    chrom, start, end = region(a)
    r = a.resolution
    if r <= 0 or start % r or end % r or not 2 <= (end - start) // r <= 1500:
        raise ValueError("Use resolution-aligned endpoints and 2–1500 bins")
    import hictkpy

    with hictkpy.File(str(a.hic), resolution=r) as f:
        if not f.is_hic() or f.resolution() != r or end > f.chromosomes().get(chrom, 0):
            raise ValueError("Check .hic format, chromosome and resolution")
        build = f.attributes().get("assembly")
        if build and build not in ("unknown", "N/A", a.assembly):
            raise ValueError(f"Assembly mismatch: {build}")
        norm = None if a.normalization == "NONE" else a.normalization
        mat = f.fetch(a.region, normalization=norm, count_type="float64").to_numpy()
        if (
            mat.shape != ((end - start) // r,) * 2
            or not np.allclose(mat, mat.T, equal_nan=True)
            or np.isinf(mat).any()
            or np.nanmin(mat) < 0
            or not (mat > 0).any()
        ):
            raise ValueError("Empty or invalid contact matrix")
        bins = np.arange(start, end, r)
        pd.DataFrame(mat, index=bins, columns=bins).to_csv(
            out / "contacts.csv", index_label="start"
        )


def signals(a, out, steps):
    import pyBigWig

    if not a.track or len(a.track) > 8:
        raise ValueError("Supply 1–8 --track LABEL=path.bw")
    sites = None
    if a.sites or "profile" in steps:
        sites = read(a.sites, "gene chrom tss strand", "gene")
        numeric(sites, "tss")
        if (sites.tss % 1 != 0).any() or not sites.strand.isin(["+", "-"]).all():
            raise ValueError("Invalid TSS or strand")
        sites.tss = sites.tss.astype(int)
    if "browser" in steps:
        chrom, start, end = region(a)
        if end - start < a.bins:
            raise ValueError("More bins than bases")
        edges = np.linspace(start, end, a.bins + 1).astype(int)
        browser = pd.DataFrame(dict(start=edges[:-1], end=edges[1:]))
        if sites is not None:
            sites[(sites.chrom == chrom) & sites.tss.between(start, end - 1)].to_csv(
                out / "markers.csv", index=False
            )
    matrices = []
    seen = set()
    for item in a.track:
        label, _, path = item.partition("=")
        if (
            not re.fullmatch(r"[A-Za-z][A-Za-z0-9_.-]{0,39}", label)
            or label in seen | {"start", "end"}
            or not Path(path).is_file()
        ):
            raise ValueError("Invalid track label, duplicate or missing file")
        seen.add(label)
        with pyBigWig.open(path) as bw:
            if not bw.isBigWig():
                raise ValueError("Expected bigWig")

            def get(c, l, h):
                if l < 0 or h > bw.chroms().get(c, 0):
                    raise ValueError(f"Out of track bounds: {c}:{l}-{h}")
                v = np.array(bw.stats(c, l, h, nBins=a.bins, exact=True), dtype=float)
                if not np.isfinite(v).any():
                    raise ValueError(f"No recorded signal: {label} {c}:{l}-{h}")
                return v

            if "browser" in steps:
                browser[label] = get(chrom, start, end)
            if "profile" in steps:
                if a.flank < 1 or (2 * a.flank) % a.bins:
                    raise ValueError("Use bins dividing twice the flank")
                for row in sites.itertuples():
                    center = row.tss + int(row.strand == "-")
                    v = get(row.chrom, center - a.flank, center + a.flank)
                    matrices.append(
                        [label, row.gene, *(v if row.strand == "+" else v[::-1])]
                    )
    if "browser" in steps:
        browser.to_csv(out / "browser.csv", index=False)
    if matrices:
        offsets = np.arange(a.bins) * (2 * a.flank // a.bins) - a.flank
        df = pd.DataFrame(matrices, columns=["track", "gene", *offsets])
        df.to_csv(out / "profiles.csv", index=False)
        df.drop(columns="gene").groupby("track").mean().to_csv(out / "profile_mean.csv")


def run(a):
    steps = set(a.analyses.split(","))
    available = {k for k, v in PANELS.items() if v in steps}
    plots = (
        available
        if a.plots == "all"
        else set() if a.plots == "none" else set(a.plots.split(","))
    )
    if (
        steps - set(PANELS.values())
        or plots - available
        or set(a.formats.split(",")) - {"png", "pdf", "svg"}
    ):
        raise ValueError("Unknown analysis, inactive panel or invalid format")
    if not 0 < a.alpha < 1 or not 2 <= a.top <= 100 or not 2 <= a.bins <= 5000:
        raise ValueError("Check alpha, top (2–100) and bins (2–5000)")
    if steps & {"browser", "profile", "hic"} and not a.assembly:
        raise ValueError("Specify --assembly for all positional inputs")
    with tempfile.TemporaryDirectory(dir=a.out) as tmp:
        out = Path(tmp)
        if steps & {"differential", "joint", "enrichment"}:
            molecular(a, out, steps)
        if "hic" in steps:
            contact(a, out)
        if steps & {"browser", "profile"}:
            signals(a, out, steps)
        if plots:
            from .omics_plot import draw

            draw(a, out, plots)
        (out / "run.json").write_text(
            json.dumps(
                dict(version=__version__, options=vars(a), panels=sorted(plots)),
                default=str,
                indent=2,
            )
        )
        for f in out.iterdir():
            f.rename(a.out / f.name)
