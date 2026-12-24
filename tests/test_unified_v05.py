"""Unit tests for VaxScope v0.5.0 unified modules, prep, engine and n=1 inference."""

from pathlib import Path
import numpy as np
import pandas as pd

from vaxscope.modules import (
    annotate_modules,
    fit_multi_sample_modules,
    fit_single_sample_modules,
    score_gene_sets,
)
from vaxscope.engine import (
    fit_bundle,
    fit_predict_engines,
    load_bundle,
    make_response_labels,
    predict_bundle,
    save_bundle,
)
from vaxscope.prep import build_fastq_commands, counts_to_table


def test_three_tier_modules_and_annotation():
    rng = np.random.default_rng(7)
    n_samples, n_genes = 30, 80
    genes = [f"G{i}" for i in range(n_genes)]
    base = pd.DataFrame(rng.uniform(0, 1, size=(n_samples, n_genes)), columns=genes)
    # Plant a coherent gene block in G0..G11
    signal = rng.normal(0, 0.25, size=(n_samples, 1))
    delta = pd.DataFrame(rng.normal(0, 0.1, size=(n_samples, n_genes)), columns=genes)
    delta.iloc[:, :12] += signal

    sc_mods = fit_single_sample_modules(delta, base, max_genes=80, per_sample_k=4, n_modules=6, min_genes=5, seed=42)
    mc_mods = fit_multi_sample_modules(delta, max_genes=80, n_modules=6, min_genes=5)
    assert len(sc_mods) >= 2
    assert len(mc_mods) >= 2

    sc_scores, _ = score_gene_sets(delta, sc_mods, prefix="sclust__", min_genes=5, min_coverage=0.6)
    mc_scores, _ = score_gene_sets(delta, mc_mods, prefix="mclust__", min_genes=5, min_coverage=0.6)
    assert sc_scores.shape[0] == n_samples and sc_scores.shape[1] >= 2
    assert mc_scores.shape[0] == n_samples and mc_scores.shape[1] >= 2

    ref = {"Mitotic_Pathway": {f"G{i}" for i in range(12)}, "Other_Pathway": {f"G{i}" for i in range(40, 55)}}
    anno = annotate_modules(mc_mods, ref, set(genes), min_overlap=2, top_n=2)
    assert not anno.empty
    assert (anno["q"] <= 1.0).all()


def test_response_labels_and_engines():
    pre = pd.Series([10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10])
    post = pd.Series([50, 80, 40, 160, 60, 10, 15, 10, 12, 18, 25, 30])
    labels, info = make_response_labels(pre, post, high_fold=4.0, low_fold=2.0, min_per_class=5)
    assert info["evaluable"] is True
    assert info["n_high"] == 5 and info["n_low"] == 5 and info["n_excluded_mid"] == 2
    assert labels.isna().sum() == 2

    rng = np.random.default_rng(42)
    y = np.array([0, 1] * 20)
    x = rng.normal(size=(40, 15))
    x[:, 0] += y * 1.4
    preds, kept, best, _ = fit_predict_engines(x[:30], y[:30], x[30:], task="classification", k=8, seed=42)
    assert {"baseline", "core", "best", "consensus"} <= set(preds)
    assert len(kept) == 8
    assert best in {"logit", "lda", "nb", "rf", "extra", "boost", "mlp"}

    # Regression with optional --anchor
    y0 = rng.normal(4.0, 1.0, size=40)
    y_post = y0 + 0.8 * x[:, 0] + rng.normal(0, 0.3, size=40)
    rpreds, _, rbest, _ = fit_predict_engines(
        x[:30], y_post[:30], x[30:], task="regression", k=8, seed=42, anchor_tr=y0[:30], anchor_te=y0[30:]
    )
    assert {"baseline", "core", "best", "consensus"} <= set(rpreds)
    assert rbest in {"ridge", "enet", "svr", "rf", "extra", "boost", "mlp"}


def test_single_subject_n1_bundle_and_prep(tmp_path: Path):
    rng = np.random.default_rng(11)
    n = 36
    y = np.array([0, 1] * (n // 2))
    df = pd.DataFrame({"id": [f"P{i}" for i in range(n)], "target": y})
    for j in range(12):
        df[f"module__M{j}"] = rng.normal(size=n) + (0.9 * y if j < 2 else 0.0)
    bundle = fit_bundle(df, task="classification", k=6, seed=42, mode="all")
    bpath = tmp_path / "model.pkl"
    save_bundle(bundle, bpath)
    loaded = load_bundle(bpath)
    # Single-subject (n=1) projection!
    one = df.iloc[[0]].drop(columns=["target"])
    pred_one = predict_bundle(loaded, one)
    assert len(pred_one) == 1
    assert {"core", "consensus", "predicted_class"} <= set(pred_one.columns)

    # FASTQ dry-run + count-matrix prep
    sheet = pd.DataFrame({
        "id": ["P1", "P1", "P2", "P2"],
        "sample_id": ["S1_D0", "S1_D7", "S2_D0", "S2_D7"],
        "visit": ["D0", "D7", "D0", "D7"],
        "r1": ["a_1.fq.gz", "b_1.fq.gz", "c_1.fq.gz", "d_1.fq.gz"],
    })
    cmds = build_fastq_commands(sheet, tmp_path / "fq", "salmon", None, None, 2)
    assert len(cmds) == 8
    counts = pd.DataFrame({
        "gene": [f"G{i}" for i in range(20)],
        "S1_D0": rng.integers(10, 500, 20),
        "S1_D7": rng.integers(10, 500, 20),
        "S2_D0": rng.integers(10, 500, 20),
        "S2_D7": rng.integers(10, 500, 20),
    })
    table, _ = counts_to_table(counts, sheet)
    assert len(table) == 2
    assert any(c.startswith("gene__") for c in table.columns)


def test_unified_v05_demo_end_to_end(tmp_path: Path):
    import sys

    examples_dir = Path(__file__).resolve().parent.parent / "examples"
    sys.path.insert(0, str(examples_dir))
    try:
        from unified_v05_demo import run_demo
    finally:
        sys.path.pop(0)

    res = run_demo(tmp_path / "v05_demo", plot_path=None, seed=42)
    assert res["label_info"]["evaluable"] is True
    assert res["n_annotations"] >= 1
    assert res["cls_summary"].loc["core", "auroc"] > 0.85
    assert res["cls_summary"].loc["consensus", "auroc"] > 0.85
    assert res["reg_summary"].loc[("anchored", "core"), "mae"] < res["reg_summary"].loc[("anchored", "baseline"), "mae"]
    assert len(res["n1_pred"]) == 1
    assert (tmp_path / "v05_demo" / "locked_demo_bundle.pkl").exists()
    assert (tmp_path / "v05_demo" / "n1_prediction.csv").exists()

