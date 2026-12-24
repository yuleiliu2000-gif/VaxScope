"""End-to-end VaxScope v0.5.0 unified workflow demo (synthetic data).

Demonstrates:
  1. Count-matrix ingestion (`vaxscope.prep.counts_to_table`) & FASTQ plan dry-run
  2. Three-tier immunological module engineering strictly inside training folds:
       - Tier 1: Prior BTM gene sets (`module__*`)
       - Tier 2: Single-sample unsupervised clusters (`sclust__SC*`)
       - Tier 3: Multi-sample co-expression clusters (`mclust__MC*`)
     plus automated hypergeometric BH-FDR functional annotation
  3. 3-tier fold-change response labeling (High >= 4x, Low < 2x, exclude 2-4x)
  4. Leave-one-study-out evaluation across VaxScope Core, Best (7-family),
     and Consensus engines for BOTH High/Low classification and peak titre regression
     (direct RNA-only and optional --anchor compatibility)
  5. Locked portable model fitting (`fit_bundle`) and single-subject (n=1)
     zero-refit prediction (`predict_bundle`) with latency measurement
  6. Optional compact summary (`--plot <path.png>`) and example-sample prediction
     (`--samples-plot <path.png>`) visualizations
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

from vaxscope.engine import (
    compute_metrics,
    fit_bundle,
    fit_predict_engines,
    load_bundle,
    make_response_labels,
    predict_bundle,
    save_bundle,
)
from vaxscope.modules import (
    annotate_modules,
    fit_multi_sample_modules,
    fit_single_sample_modules,
    score_gene_sets,
)
from vaxscope.prep import build_fastq_commands, counts_to_table


def generate_synthetic_cohort(seed: int = 42, n_studies: int = 6, per_study: int = 24):
    """Create a realistic synthetic multi-study paired D0/D7 count dataset."""
    rng = np.random.default_rng(seed)
    n_genes = 160
    genes = [f"G{i:03d}" for i in range(n_genes)]

    # Prior Tier-1 BTM-like gene sets (10 modules x 12 genes)
    prior_modules = {f"BTM{m+1:02d}": genes[m * 12 : (m + 1) * 12] for m in range(10)}
    # Reference pathway library for automated functional annotation
    ref_pathways = {
        "GO:Plasma_Cell_Differentiation": set(genes[0:14]),
        "GO:Mitotic_Cell_Cycle_E2F": set(genes[12:26]),
        "GO:Type_I_Interferon_Signaling": set(genes[24:38]),
        "GO:Extracellular_Matrix_Platelet": set(genes[36:50]),
        "GO:Myeloid_Innate_Activation": set(genes[48:64]),
        "GO:T_Cell_Receptor_Signaling": set(genes[64:84]),
        "GO:Ribosome_Biogenesis": set(genes[84:108]),
    }

    sheet_rows = []
    count_cols: dict[str, np.ndarray] = {}
    meta_rows = []

    for s_idx in range(n_studies):
        study = f"S{s_idx + 1}"
        # Study-level multiplicative batch shift (removed by within-sample ranks)
        study_shift = rng.normal(0.0, 0.35, size=n_genes)
        for j in range(per_study):
            pid = f"{study}_P{j + 1:02d}"
            # Latent responder signal + baseline immunity
            prog_peak = rng.normal(0.0, 1.0)
            prog_ifn = rng.normal(0.0, 1.0)
            pre_log2 = float(np.clip(rng.normal(4.2, 1.1), 2.0, 7.5))
            # True log2 fold-change driven by plasma + mitotic + IFN programs
            log2_fc = 1.55 + 1.15 * prog_peak + 0.45 * prog_ifn + rng.normal(0.0, 0.65)
            post_log2 = pre_log2 + max(0.0, log2_fc)

            # Simulate D0 and D7 log-expression -> negative-binomial-like counts
            base_expr = rng.normal(6.0, 0.8, size=n_genes) + study_shift
            delta_expr = rng.normal(0.0, 0.30, size=n_genes)
            # Plant coherent transcriptional response blocks:
            # Block 1 (G000..G011, plasma) & Block 2 (G012..G023, mitotic) track prog_peak
            delta_expr[0:12] += 0.95 * prog_peak
            delta_expr[12:24] += 0.85 * prog_peak
            # Block 3 (G024..G035, IFN) tracks prog_ifn
            delta_expr[24:36] += 0.75 * prog_ifn
            # Unannotated co-expressed block (G120..G135) outside prior BTM01..10
            delta_expr[120:136] += 0.90 * prog_peak

            d0_counts = np.maximum(1, np.round(np.exp(np.clip(base_expr, 1.0, 12.0)))).astype(int)
            d7_counts = np.maximum(1, np.round(np.exp(np.clip(base_expr + delta_expr, 1.0, 12.0)))).astype(int)

            sid_d0 = f"{pid}_D0"
            sid_d7 = f"{pid}_D7"
            count_cols[sid_d0] = d0_counts
            count_cols[sid_d7] = d7_counts
            sheet_rows.append({"id": pid, "sample_id": sid_d0, "visit": "D0", "study": study, "r1": f"fastq/{sid_d0}_R1.fq.gz"})
            sheet_rows.append({"id": pid, "sample_id": sid_d7, "visit": "D7", "study": study, "r1": f"fastq/{sid_d7}_R1.fq.gz"})
            meta_rows.append(
                {
                    "id": pid,
                    "study": study,
                    "clinical__baseline": pre_log2,
                    "clinical__age": float(rng.integers(20, 68)),
                    "pre_hai": float(2.0 ** pre_log2),
                    "post_hai": float(2.0 ** post_log2),
                    "target_reg": post_log2,
                }
            )

    counts_df = pd.DataFrame({"gene": genes, **count_cols})
    sheet_df = pd.DataFrame(sheet_rows)
    meta_df = pd.DataFrame(meta_rows)
    modules_df = pd.DataFrame(
        [(m, g) for m, glist in prior_modules.items() for g in glist],
        columns=["module", "gene"],
    )
    return counts_df, sheet_df, meta_df, modules_df, prior_modules, ref_pathways


def render_summary_plot(cls_summary: pd.DataFrame, reg_summary: pd.DataFrame, n1_pred: pd.DataFrame, out_png: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "font.family": ["Arial", "DejaVu Sans"],
            "font.size": 8.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#5f7382",
            "text.color": "#162836",
        }
    )
    TEAL, BLUE, ORANGE, GREY = "#007b71", "#32699c", "#c45c26", "#7a8d9b"

    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.6), dpi=220, facecolor="white")
    fig.subplots_adjust(left=0.06, right=0.98, top=0.83, bottom=0.20, wspace=0.32)

    # Panel a: LOSO Classification (AUROC & Brier)
    ax = axes[0]
    order = ["baseline", "core", "best", "consensus"]
    labels = ["Baseline", "Core", "Best (7-fam)", "Consensus"]
    cols = [GREY, TEAL, ORANGE, BLUE]
    aucs = [cls_summary.loc[m, "auroc"] for m in order]
    briers = [cls_summary.loc[m, "brier"] for m in order]
    x = np.arange(len(order))
    bars = ax.bar(x, aucs, width=0.58, color=cols, edgecolor="white", lw=0.8)
    ax.axhline(0.5, color="#9ab0bf", ls="--", lw=0.9)
    for b, a, br in zip(bars, aucs, briers):
        ax.text(
            b.get_x() + b.get_width() / 2,
            a + 0.02,
            f"{a:.3f}\n(B={br:.3f})",
            ha="center",
            va="bottom",
            fontsize=7.2,
            color="#162836",
        )
    ax.set_xticks(x, labels, rotation=16, ha="right")
    ax.set_ylim(0.35, 1.08)
    ax.set_ylabel("Held-out LOSO AUROC (↑)")
    ax.set_title("a  RNA-only High/Low classification", fontweight="bold", loc="left", fontsize=9.2, pad=8)
    ax.grid(axis="y", color="#e6edf1", lw=0.6)
    ax.set_axisbelow(True)

    # Panel b: LOSO Regression MAE (Direct vs Anchored)
    ax = axes[1]
    w = 0.34
    direct_mae = [reg_summary.loc[("direct", m), "mae"] for m in order]
    anchor_mae = [reg_summary.loc[("anchored", m), "mae"] for m in order]
    b1 = ax.bar(x - w / 2, direct_mae, width=w, color=BLUE, alpha=0.88, label="RNA-only direct")
    b2 = ax.bar(x + w / 2, anchor_mae, width=w, color=TEAL, alpha=0.92, label="Optional --anchor")
    for b in list(b1) + list(b2):
        h = b.get_height()
        ax.text(b.get_x() + b.get_width() / 2, h + 0.03, f"{h:.2f}", ha="center", va="bottom", fontsize=6.9)
    ax.set_xticks(x, labels, rotation=16, ha="right")
    ax.set_ylim(0, max(direct_mae + anchor_mae) * 1.24)
    ax.set_ylabel("Held-out LOSO MAE (↓, log₂ HAI)")
    ax.set_title("b  Peak titre regression (direct vs --anchor)", fontweight="bold", loc="left", fontsize=9.2, pad=8)
    ax.legend(frameon=False, fontsize=7.5, loc="upper right")
    ax.grid(axis="y", color="#e6edf1", lw=0.6)
    ax.set_axisbelow(True)

    # Panel c: Single-subject (n=1) locked prediction across 7-family bank + Core + Consensus
    ax = axes[2]
    row = n1_pred.iloc[0]
    mkeys = ["logit", "lda", "nb", "rf", "extra", "boost", "mlp", "core", "consensus"]
    mlbls = ["Logit", "LDA", "NB", "RF", "ExtraTrees", "HistGB", "MLP", "VaxScope Core", "Consensus"]
    mvals = [float(row[k]) for k in mkeys]
    mcols = ["#7a99b3"] * 7 + [TEAL, BLUE]
    y_pos = np.arange(len(mkeys))
    ax.barh(y_pos, mvals, height=0.62, color=mcols, edgecolor="white", lw=0.6)
    ax.axvline(0.5, color=ORANGE, ls="--", lw=1.0)
    for yi, v in zip(y_pos, mvals):
        ax.text(min(v + 0.02, 0.99), yi, f"{v:.2f}", va="center", ha="left", fontsize=7.2,
                fontweight="bold" if yi >= 7 else "normal")
    ax.set_yticks(y_pos, mlbls, fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.15)
    ax.set_xlabel("Predicted P(High responder)")
    votes = int(row["consensus_votes_high"])
    pred_cls = str(row["predicted_class"])
    ax.set_title(f"c  Locked n=1 subject ({row['id']}: {pred_cls}, {votes}/7)", fontweight="bold", loc="left", fontsize=9.0, pad=8)
    ax.grid(axis="x", color="#e6edf1", lw=0.6)
    ax.set_axisbelow(True)

    fig.suptitle(
        "VaxScope v0.5.0 Synthetic End-to-End Verification (prep → 3-tier modules → LOSO → locked n=1)",
        fontsize=10.2,
        fontweight="bold",
        y=0.96,
        color="#142a3a",
    )
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=220)
    plt.close(fig)


def render_sample_plot(sample_df: pd.DataFrame, out_png: Path):
    """Plot individual predictions for several example held-out samples."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        "font.family": ["Arial", "DejaVu Sans"], "font.size": 8.5,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#5f7382", "text.color": "#162836",
    })
    TEAL, BLUE, ORANGE, GREY = "#007b71", "#32699c", "#c45c26", "#7a8d9b"
    df = sample_df.sort_values("consensus_prob").reset_index(drop=True)
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.7), dpi=220, facecolor="white",
                             gridspec_kw={"width_ratios": [1.45, 1.0]})
    fig.subplots_adjust(left=0.09, right=0.98, top=0.80, bottom=0.24, wspace=0.30)

    ax = axes[0]
    x = np.arange(len(df))
    ax.axhline(0.5, color=ORANGE, ls="--", lw=1.0, label="Decision threshold 0.5")
    ax.vlines(x, 0, df["consensus_prob"], color="#cfdae2", lw=0.9, zorder=1)
    ax.scatter(x, df["core_prob"], s=42, color=TEAL, edgecolors="white", lw=0.5, zorder=4, label="Core P(High)")
    ax.scatter(x, df["consensus_prob"], s=42, marker="D", color=BLUE, edgecolors="white", lw=0.5, zorder=5, label="Consensus P(High)")
    for i, r in df.iterrows():
        marker = "High" if r["true_label"] == 1 else "Low"
        ax.text(i, 1.035, marker, ha="center", va="bottom", fontsize=6.4, fontweight="bold",
                color=ORANGE if marker == "High" else GREY)
    ax.set_xticks(x, [str(s) for s in df["id"]], rotation=55, ha="right", fontsize=6.2)
    ax.set_ylim(0, 1.13)
    ax.set_xlabel("Example held-out samples (sorted by Consensus P(High))")
    ax.set_ylabel("Predicted P(High responder)")
    ax.set_title("a  Individual sample predictions (labels above: true class)", fontweight="bold", loc="left", fontsize=9.0, pad=7)
    ax.legend(frameon=False, fontsize=6.6, loc="lower right", ncol=1)
    ax.grid(axis="y", color="#e6edf1", lw=0.6)
    ax.set_axisbelow(True)

    ax2 = axes[1]
    ax2.bar(x, df["latency_ms"], color=TEAL, alpha=0.85, width=0.68)
    med = float(df["latency_ms"].median())
    ax2.axhline(med, color=ORANGE, ls="--", lw=1.0, label=f"Median {med:.1f} ms")
    ax2.set_xticks(x, [str(s) for s in df["id"]], rotation=55, ha="right", fontsize=6.2)
    ax2.set_ylabel("Single-subject latency (ms)")
    ax2.set_title("b  Zero-refit n=1 latency", fontweight="bold", loc="left", fontsize=9.0, pad=7)
    ax2.legend(frameon=False, fontsize=6.8, loc="upper right")
    ax2.grid(axis="y", color="#e6edf1", lw=0.6)
    ax2.set_axisbelow(True)
    fig.suptitle("VaxScope v0.5.0 example-sample inference from a locked portable bundle",
                 fontsize=10.0, fontweight="bold", y=0.97, color="#142a3a")
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=220)
    plt.close(fig)


def run_demo(out_dir: Path, plot_path: Path | None = None, seed: int = 42, samples_plot_path: Path | None = None) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    counts_df, sheet_df, meta_df, modules_df, prior_modules, ref_pathways = generate_synthetic_cohort(seed=seed)

    # 1. FASTQ dry-run plan + count-matrix prep -> gene-level & BTM-level tables
    fastq_cmds = build_fastq_commands(sheet_df.head(6), out_dir / "fastq_plan", "salmon", None, None, threads=4)
    gene_table, _ = counts_to_table(counts_df, sheet_df, modules_df=None)
    btm_table, btm_qc = counts_to_table(counts_df, sheet_df, modules_df=modules_df)

    # Extract participant-by-gene delta-rank matrix (from gene_table) for Tier 2 & Tier 3 discovery
    gene_cols = [c for c in gene_table.columns if c.startswith("gene__")]
    delta_genes = gene_table.set_index("id")[gene_cols].rename(columns=lambda c: c.replace("gene__", "", 1))

    # Build 3-tier High/Low response labels (High >=4x, Low <2x, exclude 2-4x)
    labels, label_info = make_response_labels(meta_df["pre_hai"], meta_df["post_hai"], high_fold=4.0, low_fold=2.0)
    meta_df["target_cls"] = labels.values

    merged = meta_df.merge(btm_table[["id"] + [c for c in btm_table.columns if c.startswith("module__")]], on="id")
    merged = merged.set_index("id")

    # 2. Leakage-guarded Leave-One-Study-Out (LOSO) with fold-only Tier 2 & Tier 3 clustering
    studies = sorted(merged["study"].unique())
    cls_fold_rows = []
    reg_fold_rows = []
    annot_frames = []

    for held in studies:
        tr_ids = merged.index[merged["study"] != held]
        te_ids = merged.index[merged["study"] == held]

        # Discover Tier-2 (single-sample) & Tier-3 (multi-sample) modules strictly inside training studies!
        sc_mods = fit_single_sample_modules(delta_genes.loc[tr_ids], max_genes=160, per_sample_k=5, n_modules=8, min_genes=5, seed=seed)
        mc_mods = fit_multi_sample_modules(delta_genes.loc[tr_ids], max_genes=160, n_modules=8, min_genes=5)

        sc_tr, _ = score_gene_sets(delta_genes.loc[tr_ids], sc_mods, prefix="sclust__", min_genes=5, min_coverage=0.6)
        sc_te, _ = score_gene_sets(delta_genes.loc[te_ids], sc_mods, prefix="sclust__", min_genes=5, min_coverage=0.6)
        mc_tr, _ = score_gene_sets(delta_genes.loc[tr_ids], mc_mods, prefix="mclust__", min_genes=5, min_coverage=0.6)
        mc_te, _ = score_gene_sets(delta_genes.loc[te_ids], mc_mods, prefix="mclust__", min_genes=5, min_coverage=0.6)

        btm_cols = [c for c in merged.columns if c.startswith("module__")]
        x_tr_df = pd.concat([merged.loc[tr_ids, btm_cols], sc_tr, mc_tr], axis=1)
        x_te_df = pd.concat([merged.loc[te_ids, btm_cols], sc_te, mc_te], axis=1)
        shared_cols = sorted(set(x_tr_df.columns) & set(x_te_df.columns))

        if held == studies[0]:
            anno = annotate_modules(mc_mods, ref_pathways, set(delta_genes.columns), min_overlap=2, top_n=1)
            annot_frames.append(anno)

        # (a) RNA-only High/Low classification
        cls_tr_mask = merged.loc[tr_ids, "target_cls"].notna().values
        cls_te_mask = merged.loc[te_ids, "target_cls"].notna().values
        xtr_c = x_tr_df.loc[tr_ids[cls_tr_mask], shared_cols].to_numpy(float)
        ytr_c = merged.loc[tr_ids[cls_tr_mask], "target_cls"].to_numpy(float)
        xte_c = x_te_df.loc[te_ids[cls_te_mask], shared_cols].to_numpy(float)
        yte_c = merged.loc[te_ids[cls_te_mask], "target_cls"].to_numpy(float)
        g_tr_c = merged.loc[tr_ids[cls_tr_mask], "study"].to_numpy()

        c_preds, _, c_best, _ = fit_predict_engines(
            xtr_c, ytr_c, xte_c, task="classification", k=10, seed=seed, inner_groups=g_tr_c
        )
        for mname in ("baseline", "core", "best", "consensus"):
            m = compute_metrics(yte_c, c_preds[mname], "classification")
            cls_fold_rows.append({"study": held, "model": mname, "selected_best": c_best, **m})

        # (b) Peak titre regression: RNA-only direct AND optional --anchor
        xtr_r = x_tr_df[shared_cols].to_numpy(float)
        ytr_r = merged.loc[tr_ids, "target_reg"].to_numpy(float)
        xte_r = x_te_df[shared_cols].to_numpy(float)
        yte_r = merged.loc[te_ids, "target_reg"].to_numpy(float)
        a_tr = merged.loc[tr_ids, "clinical__baseline"].to_numpy(float)
        a_te = merged.loc[te_ids, "clinical__baseline"].to_numpy(float)
        g_tr_r = merged.loc[tr_ids, "study"].to_numpy()

        for mode_label, atr, ate in [("direct", None, None), ("anchored", a_tr, a_te)]:
            r_preds, _, r_best, _ = fit_predict_engines(
                xtr_r, ytr_r, xte_r, task="regression", k=10, seed=seed,
                anchor_tr=atr, anchor_te=ate, inner_groups=g_tr_r,
            )
            for mname in ("baseline", "core", "best", "consensus"):
                m = compute_metrics(yte_r, r_preds[mname], "regression")
                reg_fold_rows.append({"mode": mode_label, "study": held, "model": mname, "selected_best": r_best, **m})

    cls_df = pd.DataFrame(cls_fold_rows)
    reg_df = pd.DataFrame(reg_fold_rows)
    cls_summary = cls_df.groupby("model")[["auroc", "auprc", "brier", "ece"]].mean()
    reg_summary = reg_df.groupby(["mode", "model"])[["mae", "rmse", "rho"]].mean()

    # 3. Fit locked portable bundle on S1..S5 and predict a single n=1 subject from S6
    train_s = merged[(merged["study"] != studies[-1]) & merged["target_cls"].notna()].copy()
    test_s = merged[(merged["study"] == studies[-1]) & merged["target_cls"].notna()].copy()

    # Lock Tier-2 & Tier-3 gene sets on training cohort
    sc_lock = fit_single_sample_modules(delta_genes.loc[train_s.index], max_genes=160, per_sample_k=5, n_modules=8, min_genes=5, seed=seed)
    mc_lock = fit_multi_sample_modules(delta_genes.loc[train_s.index], max_genes=160, n_modules=8, min_genes=5)
    sc_tr_l, _ = score_gene_sets(delta_genes.loc[train_s.index], sc_lock, prefix="sclust__", min_genes=5, min_coverage=0.6)
    mc_tr_l, _ = score_gene_sets(delta_genes.loc[train_s.index], mc_lock, prefix="mclust__", min_genes=5, min_coverage=0.6)
    sc_te_l, _ = score_gene_sets(delta_genes.loc[test_s.index], sc_lock, prefix="sclust__", min_genes=5, min_coverage=0.6)
    mc_te_l, _ = score_gene_sets(delta_genes.loc[test_s.index], mc_lock, prefix="mclust__", min_genes=5, min_coverage=0.6)

    btm_cols = [c for c in merged.columns if c.startswith("module__")]
    fit_df = pd.concat([train_s[btm_cols], sc_tr_l, mc_tr_l], axis=1).reset_index()
    fit_df["target"] = train_s["target_cls"].values

    bundle = fit_bundle(
        fit_df,
        task="classification",
        k=10,
        seed=seed,
        mode="all",
        locked_gene_sets={**prior_modules, **sc_lock, **mc_lock},
    )
    bundle_path = out_dir / "locked_demo_bundle.pkl"
    save_bundle(bundle, bundle_path)
    reloaded = load_bundle(bundle_path)

    # Pick one High responder from held-out study S6 for single-subject (n=1) inference
    hi_candidates = test_s[test_s["target_cls"] == 1.0].index
    one_id = hi_candidates[0] if len(hi_candidates) else test_s.index[0]
    one_row = pd.concat([test_s.loc[[one_id], btm_cols], sc_te_l.loc[[one_id]], mc_te_l.loc[[one_id]]], axis=1).reset_index()

    t0 = time.perf_counter()
    n1_pred = predict_bundle(reloaded, one_row)
    n1_ms = (time.perf_counter() - t0) * 1000.0

    # Score several example held-out samples one at a time (n=1) for the example-sample figure.
    sample_rows = []
    for sid in test_s.index[:12]:
        one = pd.concat([test_s.loc[[sid], btm_cols], sc_te_l.loc[[sid]], mc_te_l.loc[[sid]]], axis=1).reset_index()
        t_s = time.perf_counter()
        p = predict_bundle(reloaded, one)
        ms = (time.perf_counter() - t_s) * 1000.0
        sample_rows.append({
            "id": sid,
            "true_label": int(test_s.loc[sid, "target_cls"]),
            "true_target": float(test_s.loc[sid, "target_reg"]),
            "core_prob": float(p["core"].iloc[0]),
            "consensus_prob": float(p["consensus"].iloc[0]),
            "predicted_class": str(p["predicted_class"].iloc[0]),
            "latency_ms": ms,
        })
    sample_df = pd.DataFrame(sample_rows)
    sample_df.to_csv(out_dir / "sample_predictions.csv", index=False)

    # Save tables
    cls_summary.to_csv(out_dir / "loso_classification_summary.csv")
    reg_summary.to_csv(out_dir / "loso_regression_summary.csv")
    n1_pred.to_csv(out_dir / "n1_prediction.csv", index=False)
    anno_df = annot_frames[0] if annot_frames else pd.DataFrame()
    if not anno_df.empty:
        anno_df.to_csv(out_dir / "module_annotations.csv", index=False)

    if plot_path is not None:
        render_summary_plot(cls_summary, reg_summary, n1_pred, plot_path)
    if samples_plot_path is not None:
        render_sample_plot(sample_df, samples_plot_path)

    # Print clean structured report
    print("VaxScope v0.5.0 Synthetic End-to-End Demo")
    print("=" * 60)
    print(f"1. Prep: {len(gene_table)} participants x {len(gene_cols)} genes; "
          f"Tier-1 BTM pass: {int(btm_qc['eligible'].sum())}/{len(btm_qc)}; "
          f"FASTQ dry-run cmds (3 subjects): {len(fastq_cmds)}")
    print(f"2. 3-Tier Labels (>=4x High / <2x Low): "
          f"High={label_info['n_high']}, Low={label_info['n_low']}, "
          f"Excluded 2-4x={label_info['n_excluded_mid']} (evaluable={label_info['evaluable']})")
    if not anno_df.empty:
        top_a = anno_df.sort_values("q").iloc[0]
        print(f"3. Top Tier-3 Module Annotation: {top_a['module']} -> {top_a['term']} "
              f"(overlap={int(top_a['overlap'])}/{int(top_a['module_size'])}, BH q={top_a['q']:.3e})")
    print("\n4. Leave-One-Study-Out RNA-only High/Low Classification (6 studies):")
    print(cls_summary.loc[["baseline", "core", "best", "consensus"]].round(4).to_string())
    print("\n5. Leave-One-Study-Out Peak Titre Regression (Direct vs --anchor):")
    print(reg_summary.loc[[("direct", m) for m in ("baseline", "core", "best", "consensus")] +
                          [("anchored", m) for m in ("baseline", "core", "best", "consensus")]].round(4).to_string())
    r0 = n1_pred.iloc[0]
    print(f"\n6. Locked Single-Subject (n=1) Inference ({one_id}, true=High):")
    print(f"   Core P(High)={r0['core']:.4f} | Consensus P(High)={r0['consensus']:.4f} | "
          f"Votes={int(r0['consensus_votes_high'])}/7 | Class={r0['predicted_class']} | "
          f"Latency={n1_ms:.1f} ms")
    return {
        "label_info": label_info,
        "cls_summary": cls_summary,
        "reg_summary": reg_summary,
        "n1_pred": n1_pred,
        "n1_ms": n1_ms,
        "n_annotations": len(anno_df),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="Output directory for demo tables and bundle")
    parser.add_argument("--plot", type=Path, default=None, help="Optional PNG path for 3-panel summary figure")
    parser.add_argument("--samples-plot", type=Path, default=None, help="Optional PNG path for example-sample predictions figure")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    run_demo(args.out, plot_path=args.plot, seed=args.seed, samples_plot_path=args.samples_plot)


if __name__ == "__main__":
    main()
