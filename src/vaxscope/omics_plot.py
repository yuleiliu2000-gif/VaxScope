"""Independent optional panels. No plotting imports on the statistics-only path."""

import textwrap
import numpy as np
import pandas as pd
import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.colors import LinearSegmentedColormap

TEAL, INK, GREY, ORANGE = "#007E79", "#17384A", "#A6B7C4", "#C75A23"
DIV = LinearSegmentedColormap.from_list("div", [ORANGE, "#F7F8F9", TEAL])
SEQ = LinearSegmentedColormap.from_list("seq", ["#F5F8FA", "#6DBAB4", "#08495B"])


def draw(a, out, plots):
    def load(name, **kw):
        return pd.read_csv(
            out / (name + ".csv"), keep_default_na=False, na_values=[""], **kw
        )

    def save(fig, name):
        for fmt in a.formats.split(","):
            fig.savefig(
                out / (name + "." + fmt), dpi=350, bbox_inches="tight", pad_inches=0.12
            )
        fig.clear()

    with mpl.rc_context(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.titleweight": "bold",
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
            "axes.edgecolor": "#94A8B3",
        }
    ):
        if "volcano" in plots:
            for i, (layer, d) in enumerate(
                load("effects", dtype={"layer": str}).groupby("layer", sort=False), 1
            ):
                fig = Figure(figsize=(5, 3.4))
                ax = fig.subplots()
                sig = d.q <= a.alpha
                col = np.where(sig, np.where(d.effect > 0, TEAL, ORANGE), GREY)
                ax.scatter(
                    d.effect,
                    -np.log10(d.q.clip(lower=1e-300)),
                    c=col,
                    s=8,
                    lw=0,
                    alpha=0.7,
                    rasterized=True,
                )
                ax.axvline(0, lw=0.6, color=INK)
                ax.axhline(-np.log10(a.alpha), ls="--", lw=0.7, color=INK)
                ax.set(
                    xlabel="Mean difference or supplied effect", ylabel="−log₁₀ (BH q)"
                )
                ax.set_title(
                    f"{layer}   ·   {sig.sum():,} of {len(d):,} at q ≤ {a.alpha:g}",
                    loc="left",
                )
                save(fig, "volcano_" + str(i))
        if "dot" in plots:
            d = load("enrichment").dropna(subset=["q"]).head(a.top).iloc[::-1]
            if d.empty:
                raise ValueError("No testable gene sets")
            labels = [
                textwrap.fill(f"{m}   /   {l} {c}", 48)
                for m, l, c in zip(d.module, d.modality, d.contrast)
            ]
            fig = Figure(
                figsize=(6, 1.5 + 0.35 * sum(s.count(chr(10)) + 1 for s in labels))
            )
            ax = fig.subplots()
            pts = ax.scatter(
                d.overlap / d.tested_members,
                np.arange(len(d)),
                s=12 + 100 * d.overlap / max(d.overlap.max(), 1),
                c=-np.log10(d.q.clip(lower=1e-300)),
                cmap=SEQ,
                edgecolors=INK,
                lw=0.5,
            )
            ax.set_yticks(range(len(d)), labels)
            ax.set_xlabel("Fraction of measured members called as hits")
            ax.set_title("Enrichment   ·   size reflects overlap count", loc="left")
            fig.colorbar(pts, ax=ax, label="−log₁₀ (BH q)", shrink=0.65)
            save(fig, "dot")
        if "scatter" in plots:
            d = load("joint")
            for i, row in enumerate(
                load("correlations", dtype={"x": str, "y": str}).itertuples(), 1
            ):
                fig = Figure(figsize=(4.5, 3.7))
                ax = fig.subplots()
                fg = d.sets.notna() if "sets" in d else d.concordant
                for mask, c, label in [
                    (~fg, GREY, "Other"),
                    (
                        fg,
                        TEAL,
                        "Set members" if "sets" in d else "Same sign in all layers",
                    ),
                ]:
                    ax.scatter(
                        d.loc[mask, "effect_" + row.x],
                        d.loc[mask, "effect_" + row.y],
                        color=c,
                        alpha=0.65,
                        s=10,
                        lw=0,
                        label=label,
                        rasterized=True,
                    )
                ax.axvline(0, color=INK, lw=0.55)
                ax.axhline(0, color=INK, lw=0.55)
                ax.set(xlabel=row.x + " effect", ylabel=row.y + " effect")
                ax.set_title(
                    f"Spearman ρ = {row.spearman:.3f}   ·   n = {row.n:,}", loc="left"
                )
                ax.legend(
                    frameon=False,
                    loc="upper center",
                    bbox_to_anchor=(0.5, -0.2),
                    ncol=2,
                )
                save(fig, "scatter_" + str(i))
        if "cluster" in plots:
            x = load("cluster", index_col=0)
            fig = Figure(figsize=(max(4.6, 0.56 * x.shape[1]), max(3, len(x) * 0.21)))
            ax = fig.subplots()
            v = np.max(np.abs(x.values))
            im = ax.imshow(x, aspect="auto", cmap=DIV, vmin=-v, vmax=v)
            ax.set_xticks(range(x.shape[1]), x.columns, rotation=35, ha="right")
            ax.set_yticks(range(len(x)), x.index)
            ax.set_title("Average linkage   ·   selected genes", loc="left")
            fig.colorbar(im, ax=ax, label="Effect z score within layer", shrink=0.72)
            save(fig, "cluster")
        if "profile" in plots:
            x = load("profiles")
            groups = list(x.groupby("track", sort=False))
            fig = Figure(figsize=(3.6 * len(groups) + 0.5, 5.4), layout="constrained")
            axes = fig.subplots(2, len(groups), height_ratios=[1, 3], squeeze=False)
            order = (
                groups[0][1].iloc[:, 2:].mean(axis=1).sort_values(ascending=False).index
            )
            for j, (label, d) in enumerate(groups):
                v = d.iloc[:, 2:].to_numpy()[order]
                ax, bx = axes[:, j]
                mid = (np.arange(a.bins) + 0.5) * 2 * a.flank / a.bins - a.flank
                ax.plot(mid, pd.DataFrame(v).mean(), color=TEAL)
                ax.set(
                    title=label + "   ·   " + a.assembly,
                    ylabel="Mean signal",
                    xlim=(-a.flank, a.flank),
                )
                ax.tick_params(labelbottom=False)
                cmap = SEQ.copy()
                cmap.set_bad("#CCC9C2")
                im = bx.imshow(
                    v,
                    extent=[-a.flank, a.flank, len(v) + 0.5, 0.5],
                    aspect="auto",
                    cmap=cmap,
                    interpolation="nearest",
                )
                bx.set(
                    xlabel="Distance from TSS (bp)", ylabel="Sites in first-track order"
                )
                bx.axvline(0, color=INK, lw=0.5, ls=":")
                fig.colorbar(im, ax=[ax, bx], shrink=0.55, label="Track signal")
            save(fig, "profile")
        if "browser" in plots:
            x = load("browser")
            fig = Figure(figsize=(7, 1.2 + 1.35 * (x.shape[1] - 2)))
            axes = fig.subplots(x.shape[1] - 2, sharex=True, squeeze=False)[:, 0]
            for i, (label, ax) in enumerate(zip(x.columns[2:], axes)):
                ax.stairs(
                    x[label],
                    np.r_[x.start, x.end.iloc[-1]] / 1e6,
                    fill=True,
                    color=[TEAL, ORANGE][i % 2],
                )
                ax.set_ylabel(label, fontsize=7)
                ax.set_xlim(x.start.iloc[0] / 1e6, x.end.iloc[-1] / 1e6)
                if (out / "markers.csv").exists():
                    last = -np.inf
                    for r in load("markers").sort_values("tss").itertuples():
                        ax.axvline(r.tss / 1e6, color=INK, lw=0.65, ls=":")
                        if (
                            i == 0
                            and r.tss - last > (x.end.iloc[-1] - x.start.iloc[0]) * 0.12
                        ):
                            ax.text(
                                r.tss / 1e6,
                                1.04,
                                str(r.gene),
                                transform=ax.get_xaxis_transform(),
                                ha="center",
                            )
                            last = r.tss
            axes[0].set_title(a.assembly + "   ·   " + a.region, loc="left", pad=24)
            axes[-1].set_xlabel("Position (Mb)")
            save(fig, "browser")
        if "hic" in plots:
            x = load("contacts", index_col=0)
            lo, hi = x.index[0] / 1e6, (x.index[-1] + a.resolution) / 1e6
            fig = Figure(figsize=(5, 4.3))
            ax = fig.subplots()
            im = ax.imshow(
                np.log1p(x),
                extent=(lo, hi, hi, lo),
                cmap="magma_r",
                interpolation="nearest",
            )
            ax.set(xlabel="Position (Mb)", ylabel="Position (Mb)")
            ax.set_title(
                f"{a.assembly}   ·   {a.region}   ·   {a.resolution:,} bp",
                loc="left",
                fontsize=9,
            )
            norm = "raw counts" if a.normalization == "NONE" else a.normalization
            fig.colorbar(im, ax=ax, shrink=0.8, label="ln (1 + " + norm + ")")
            save(fig, "hic")
