"""End-to-end FASTQ / count-matrix preprocessing into a VaxScope modeling table."""

from __future__ import annotations

import json
import shlex
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from .biology import score as score_btm


def register(commands):
    p = commands.add_parser(
        "prep",
        help="Convert FASTQ files or count matrices into a VaxScope modeling table",
    )
    p.add_argument("--out", required=True, type=Path)
    p.add_argument(
        "--samples",
        required=True,
        type=Path,
        help="Sample sheet CSV with id,sample_id,visit and (r1[,r2] or count column)",
    )
    p.add_argument(
        "--counts",
        type=Path,
        default=None,
        help="Optional precomputed gene-by-sample count/TPM CSV (skips alignment)",
    )
    p.add_argument(
        "--quantifier",
        choices=["salmon", "star"],
        default="salmon",
        help="FASTQ quantification backend when --counts is omitted",
    )
    p.add_argument("--index", type=Path, default=None, help="Salmon or STAR genome index")
    p.add_argument("--gtf", type=Path, default=None, help="Gene annotation GTF (for STAR/featureCounts)")
    p.add_argument("--modules", type=Path, default=None, help="Optional BTM module,gene CSV for scoring")
    p.add_argument(
        "--tx2gene",
        type=Path,
        default=None,
        help="Optional transcript-to-gene table (CSV/TSV) used to aggregate Salmon quant.sf",
    )
    p.add_argument("--min-coverage", type=float, default=0.6)
    p.add_argument("--min-cpm", type=float, default=1.0, help="Drop genes with CPM below this in <min-samples samples")
    p.add_argument("--min-samples", type=int, default=1, help="Minimum samples with CPM >= min-cpm to keep a gene")
    p.add_argument("--baseline-visit", default="D0")
    p.add_argument("--followup-visit", default="D7")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--dry-run", action="store_true", help="Write shell plan without executing FASTQ tools")


def build_fastq_commands(sheet: pd.DataFrame, out: Path, quantifier: str, index: Path | None, gtf: Path | None, threads: int):
    qc_dir = out / "qc"
    quant_dir = out / "quant"
    cmds = []
    for _, row in sheet.iterrows():
        sid = str(row["sample_id"])
        r1 = str(row["r1"])
        r2 = str(row["r2"]) if "r2" in sheet.columns and pd.notna(row.get("r2")) and str(row.get("r2")).strip() else ""
        t1 = qc_dir / f"{sid}_R1.trim.fq.gz"
        t2 = qc_dir / f"{sid}_R2.trim.fq.gz"
        report = qc_dir / f"{sid}_fastp.json"
        if r2:
            cmds.append(
                f"fastp -i {shlex.quote(r1)} -I {shlex.quote(r2)} "
                f"-o {shlex.quote(str(t1))} -O {shlex.quote(str(t2))} "
                f"-j {shlex.quote(str(report))} -h /dev/null -w {threads}"
            )
        else:
            cmds.append(
                f"fastp -i {shlex.quote(r1)} -o {shlex.quote(str(t1))} "
                f"-j {shlex.quote(str(report))} -h /dev/null -w {threads}"
            )
        idx = str(index) if index else "<INDEX_DIR>"
        if quantifier == "salmon":
            qout = quant_dir / sid
            if r2:
                cmds.append(
                    f"salmon quant -i {shlex.quote(idx)} -l A "
                    f"-1 {shlex.quote(str(t1))} -2 {shlex.quote(str(t2))} "
                    f"-p {threads} --validateMappings -o {shlex.quote(str(qout))}"
                )
            else:
                cmds.append(
                    f"salmon quant -i {shlex.quote(idx)} -l A "
                    f"-r {shlex.quote(str(t1))} -p {threads} --validateMappings -o {shlex.quote(str(qout))}"
                )
        else:
            prefix = quant_dir / f"{sid}_"
            reads = f"{shlex.quote(str(t1))} {shlex.quote(str(t2))}" if r2 else shlex.quote(str(t1))
            cmds.append(
                f"STAR --runThreadN {threads} --genomeDir {shlex.quote(idx)} "
                f"--readFilesIn {reads} --readFilesCommand zcat "
                f"--outSAMtype BAM SortedByCoordinate --outFileNamePrefix {shlex.quote(str(prefix))}"
            )
    if quantifier == "star":
        gtf_s = str(gtf) if gtf else "<ANNOTATION.gtf>"
        bams = " ".join(
            shlex.quote(str(quant_dir / f"{sid}_Aligned.sortedByCoord.out.bam"))
            for sid in sheet["sample_id"].astype(str)
        )
        has_paired = bool(
            "r2" in sheet.columns
            and sheet["r2"].notna().any()
            and sheet["r2"].astype(str).str.strip().ne("").any()
        )
        paired_flags = "-p --countReadPairs " if has_paired else ""
        cmds.append(
            f"featureCounts -T {threads} {paired_flags}-a {shlex.quote(gtf_s)} "
            f"-o {shlex.quote(str(quant_dir / 'featureCounts.txt'))} {bams}"
        )
    return cmds


def load_tx2gene(path: Path) -> pd.DataFrame:
    """Load a transcript-to-gene mapping table (with or without header)."""
    path = Path(path)
    sep = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    df = pd.read_csv(path, sep=sep, dtype=str)
    cols = [c.lower() for c in df.columns]
    if any(c in ("transcript", "transcript_id", "tx", "tx_id", "name") for c in cols) and any(
        c in ("gene", "gene_id", "gene_name", "symbol") for c in cols
    ):
        tx_col = next(c for c in df.columns if c.lower() in ("transcript", "transcript_id", "tx", "tx_id", "name"))
        gene_col = next(c for c in df.columns if c.lower() in ("gene", "gene_id", "gene_name", "symbol"))
        out = df[[tx_col, gene_col]].copy()
        out.columns = ["transcript", "gene"]
    else:
        out = pd.read_csv(path, sep=sep, header=None, dtype=str).iloc[:, :2]
        out.columns = ["transcript", "gene"]
    out["transcript"] = out["transcript"].astype(str).str.strip()
    out["gene"] = out["gene"].astype(str).str.strip()
    return out.drop_duplicates("transcript").set_index("transcript")["gene"]


def parse_salmon_quant(
    quant_dir: Path,
    sample_ids: list[str] | None = None,
    tx2gene: Path | pd.DataFrame | None = None,
    abundance: str = "NumReads",
) -> pd.DataFrame:
    """Parse Salmon quant.sf files into a gene-by-sample count/TPM matrix.

    ``quant_dir`` may be a directory containing ``<sample_id>/quant.sf``
    subdirectories (as produced by ``salmon quant -o quant/<sample_id>``) or
    a single ``quant.sf`` file. When ``tx2gene`` is given, transcript-level
    abundances are summed to gene level.
    """
    quant_dir = Path(quant_dir)
    files: dict[str, Path] = {}
    if quant_dir.is_file():
        files[quant_dir.parent.name or "sample"] = quant_dir
    elif sample_ids:
        for sid in sample_ids:
            p = quant_dir / str(sid) / "quant.sf"
            if p.exists():
                files[str(sid)] = p
    else:
        for p in sorted(quant_dir.glob("*/quant.sf")):
            files[p.parent.name] = p
        if not files and (quant_dir / "quant.sf").exists():
            files[quant_dir.name or "sample"] = quant_dir / "quant.sf"
    if not files:
        raise FileNotFoundError(f"No Salmon quant.sf files found under {quant_dir}")

    cols = {}
    for sid, p in files.items():
        df = pd.read_csv(p, sep="\t")
        if "Name" not in df.columns or abundance not in df.columns:
            raise ValueError(f"{p} lacks required columns Name/{abundance}")
        cols[sid] = pd.to_numeric(df.set_index("Name")[abundance], errors="coerce").fillna(0.0)
    mat = pd.DataFrame(cols)
    mat.index = mat.index.astype(str)
    if tx2gene is not None:
        if isinstance(tx2gene, pd.Series):
            mapping = tx2gene
        elif isinstance(tx2gene, pd.DataFrame):
            tdf = tx2gene.copy()
            if tdf.shape[1] < 2:
                raise ValueError("tx2gene DataFrame requires two columns")
            tdf = tdf.iloc[:, :2]
            tdf.columns = ["transcript", "gene"]
            mapping = tdf.drop_duplicates("transcript").set_index("transcript")["gene"]
        else:
            mapping = load_tx2gene(tx2gene)
        genes = mat.index.map(mapping)
        keep = pd.notna(genes)
        mat = mat.loc[keep].copy()
        mat.index = genes[keep]
        mat = mat.groupby(level=0).sum()
    return mat


def parse_featurecounts(path: Path, sample_ids: list[str] | None = None) -> pd.DataFrame:
    """Parse a featureCounts ``featureCounts.txt`` file into a gene-by-sample matrix."""
    path = Path(path)
    lines = path.read_text().splitlines()
    header_idx = next(
        (i for i, line in enumerate(lines) if line.strip() and not line.startswith("#")),
        None,
    )
    if header_idx is None:
        raise ValueError(f"{path} does not look like a featureCounts table")
    df = pd.read_csv(path, sep="\t", skiprows=header_idx)
    if "Geneid" not in df.columns:
        raise ValueError(f"{path} lacks a Geneid column")
    annotation = [c for c in df.columns[:6] if c in ("Geneid", "Chr", "Start", "End", "Strand", "Length")]
    count_cols = [c for c in df.columns if c not in annotation]
    if not count_cols:
        raise ValueError(f"{path} has no count columns")
    out = df.set_index("Geneid")[count_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    renamed = {}
    for c in count_cols:
        chosen = None
        if sample_ids:
            matches = [str(sid) for sid in sample_ids if str(sid) in str(c)]
            if matches:
                chosen = max(matches, key=len)
        if chosen is None:
            chosen = Path(str(c)).name
            for suffix in (".bam", ".sortedByCoord.out", ".out"):
                if chosen.endswith(suffix):
                    chosen = chosen[: -len(suffix)]
        renamed[c] = chosen
    out = out.rename(columns=renamed)
    out.index = out.index.astype(str)
    return out.groupby(level=0).sum()


def counts_to_table(
    counts: pd.DataFrame,
    sheet: pd.DataFrame,
    modules_df: pd.DataFrame | None = None,
    baseline_visit: str = "D0",
    followup_visit: str = "D7",
    min_coverage: float = 0.6,
    min_cpm: float = 1.0,
    min_samples: int = 1,
) -> tuple[pd.DataFrame, pd.DataFrame | None]:
    """Normalize gene-by-sample counts (CPM) and build participant modeling table."""
    req = {"id", "sample_id", "visit"}
    if not req <= set(sheet.columns):
        raise ValueError(f"Sample sheet requires columns {sorted(req)}")
    mat = counts.copy()
    if mat.columns[0].lower() in ("gene", "gene_id", "symbol", "unnamed: 0"):
        mat = mat.set_index(mat.columns[0])
    mat = mat.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    mat.index = mat.index.astype(str)
    mat = mat.groupby(level=0).sum()
    sample_ids = [s for s in sheet["sample_id"].astype(str) if s in mat.columns]
    if not sample_ids:
        raise ValueError("No sample_id from sample sheet found in count matrix columns")
    mat = mat[sample_ids]
    lib = mat.sum(axis=0).replace(0, np.nan)
    cpm = mat.div(lib, axis=1) * 1e6
    cpm = cpm.fillna(0.0)
    if min_cpm > 0:
        keep = (cpm >= min_cpm).sum(axis=1) >= max(1, int(min_samples))
        if keep.any():
            cpm = cpm.loc[keep]
        else:
            cpm = cpm.loc[[cpm.max(axis=1).idxmax()]]

    s = sheet[sheet["sample_id"].astype(str).isin(sample_ids)].copy()
    s["id"] = s["id"].astype(str)
    s["sample_id"] = s["sample_id"].astype(str)
    s["visit"] = s["visit"].astype(str)

    visits = sorted(s["visit"].unique())
    has_base = baseline_visit in visits
    has_fup = followup_visit in visits

    def visit_df(vname: str) -> pd.DataFrame:
        sub = s[s["visit"] == vname]
        rows = {
            pid: cpm[g["sample_id"].tolist()].mean(axis=1)
            for pid, g in sub.groupby("id", sort=False)
        }
        df = pd.DataFrame(rows).T
        df.index.name = "id"
        return df.reset_index()

    qc = None
    if has_base and has_fup:
        d0 = visit_df(baseline_visit)
        d7 = visit_df(followup_visit)
        shared = sorted(set(d0["id"]) & set(d7["id"]))
        d0 = d0[d0["id"].isin(shared)].sort_values("id").reset_index(drop=True)
        d7 = d7[d7["id"].isin(shared)].sort_values("id").reset_index(drop=True)
        if modules_df is not None:
            feat, qc = score_btm(d0, d7, modules_df, min_coverage=min_coverage)
        else:
            r0 = d0.set_index("id").rank(axis=1, pct=True)
            r7 = d7.set_index("id").rank(axis=1, pct=True)
            feat = (r7 - r0).add_prefix("gene__").reset_index()
    else:
        target_visit = followup_visit if has_fup else (baseline_visit if has_base else visits[0])
        dv = visit_df(target_visit)
        if modules_df is not None:
            feat, qc = score_btm(None, dv, modules_df, min_coverage=min_coverage)
        else:
            rv = dv.set_index("id").rank(axis=1, pct=True)
            feat = rv.add_prefix("gene__").reset_index()

    meta_cols = [c for c in s.columns if c not in ("sample_id", "visit", "r1", "r2")]
    meta = s[meta_cols].drop_duplicates("id")
    merged = meta.merge(feat, on="id", how="inner")
    return merged, qc


def run(args):
    sheet = pd.read_csv(args.samples, dtype={"id": str, "sample_id": str, "visit": str})
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    if args.counts is None:
        if "r1" not in sheet.columns:
            raise ValueError("Provide --counts or include r1 FASTQ paths in --samples")
        cmds = build_fastq_commands(
            sheet, out, args.quantifier, args.index, args.gtf, args.threads
        )
        script = out / "run_fastq_pipeline.sh"
        script.write_text("#!/usr/bin/env bash\nset -euo pipefail\n" + "\n".join(cmds) + "\n")
        (out / "prep_plan.json").write_text(
            json.dumps(
                {
                    "quantifier": args.quantifier,
                    "samples": int(len(sheet)),
                    "commands": len(cmds),
                    "dry_run": bool(args.dry_run),
                },
                indent=2,
            )
        )
        if args.dry_run:
            return {"script": str(script), "commands": len(cmds), "mode": "dry_run"}
        required_bins = ["fastp", "salmon"] if args.quantifier == "salmon" else ["fastp", "STAR", "featureCounts"]
        missing = [b for b in required_bins if shutil.which(b) is None]
        if missing:
            raise RuntimeError(
                f"Missing required FASTQ tools on PATH: {', '.join(missing)}. "
                f"Inspect {script} or re-run with --dry-run."
            )
        (out / "qc").mkdir(exist_ok=True)
        (out / "quant").mkdir(exist_ok=True)
        for cmd in cmds:
            subprocess.run(cmd, shell=True, check=True)
        sample_ids = sheet["sample_id"].astype(str).tolist()
        if args.quantifier == "salmon":
            counts = parse_salmon_quant(
                out / "quant",
                sample_ids=sample_ids,
                tx2gene=args.tx2gene,
                abundance="NumReads",
            )
        else:
            fc_path = out / "quant" / "featureCounts.txt"
            counts = parse_featurecounts(fc_path, sample_ids=sample_ids)
        counts.to_csv(out / "counts_matrix.csv")
    else:
        counts = pd.read_csv(args.counts)

    modules_df = pd.read_csv(args.modules) if args.modules else None
    table, qc = counts_to_table(
        counts,
        sheet,
        modules_df=modules_df,
        baseline_visit=args.baseline_visit,
        followup_visit=args.followup_visit,
        min_coverage=args.min_coverage,
        min_cpm=args.min_cpm,
        min_samples=args.min_samples,
    )
    table.to_csv(out / "modeling_table.csv", index=False)
    if qc is not None:
        qc.to_csv(out / "coverage.csv", index=False)
    return {
        "rows": len(table),
        "columns": len(table.columns),
        "genes": int(counts.shape[0]),
        "table": str(out / "modeling_table.csv"),
    }
