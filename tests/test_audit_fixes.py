"""Regression tests for the reviewer-audit fixes (M1-M5)."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, hypergeom

from vaxscope.engine import (
    fit_bundle,
    load_bundle,
    predict_bundle,
    save_bundle,
)
from vaxscope.modules import (
    annotate_modules,
    fit_multi_sample_modules,
)
from vaxscope.prep import (
    build_fastq_commands,
    counts_to_table,
    parse_featurecounts,
    parse_salmon_quant,
)


def test_full_grid_bh_and_bounded_clusters():
    rng = np.random.default_rng(3)
    n_samples, n_genes = 40, 90
    genes = [f"G{i}" for i in range(n_genes)]
    delta = pd.DataFrame(rng.uniform(0, 1, size=(n_samples, n_genes)), columns=genes)
    # 20 uniformly low-ranked genes should be dropped by min_mean_rank.
    delta.iloc[:, -20:] = 0.01
    mods = fit_multi_sample_modules(
        delta,
        max_genes=90,
        n_modules=5,
        min_genes=5,
        max_cluster_size=20,
        min_mean_rank=0.05,
    )
    assert mods
    assert max(len(v) for v in mods.values()) <= 20
    assert not (set(genes[-20:]) & {g for members in mods.values() for g in members})

    ref = {
        "Hit": set(genes[:18]),
        "SmallHit": set(genes[18:21]),
        **{f"Null{i}": set(genes[50 + i * 1 : 54 + i * 1]) for i in range(30)},
    }
    modules = {"A": genes[:25], "B": genes[25:50]}
    anno = annotate_modules(modules, ref, set(genes), min_overlap=2, top_n=3)
    assert not anno.empty
    # Reproduce the full-grid BH q-value for the strongest A/Hit test.
    univ = set(genes)
    ref_filtered = {k: (v & univ) for k, v in ref.items() if len(v & univ) >= 3}
    rows = []
    for mod_name, mgenes in modules.items():
        mset = set(mgenes) & univ
        for term, tset in ref_filtered.items():
            ov = len(mset & tset)
            rows.append(
                (
                    mod_name,
                    term,
                    ov,
                    float(hypergeom.sf(ov - 1, len(univ), len(tset), len(mset))),
                )
            )
    grid = pd.DataFrame(rows, columns=["module", "term", "overlap", "p"])
    grid["q"] = false_discovery_control(grid["p"].to_numpy(float), method="bh")
    expected_q = float(grid.query("module == 'A' and term == 'Hit'")["q"].iloc[0])
    got_q = float(anno.query("module == 'A' and term == 'Hit'")["q"].iloc[0])
    assert np.isclose(got_q, expected_q, rtol=1e-12)
    # Subset-only correction would be anti-conservative (smaller q).
    subset_p = grid.query("overlap >= 2")["p"].to_numpy(float)
    subset_q = false_discovery_control(subset_p, method="bh")
    assert expected_q >= float(subset_q.min()) - 1e-15


def test_bundle_best_name_and_locked_gene_set_raw_scoring(tmp_path: Path):
    rng = np.random.default_rng(21)
    n = 48
    y = np.array([0, 1] * (n // 2))
    df = pd.DataFrame({"id": [f"P{i}" for i in range(n)], "target": y})
    for j in range(20):
        df[f"G{j}"] = rng.normal(size=n) + (0.8 * y if j < 8 else 0.0)
    gene_sets = {
        "M1": [f"G{j}" for j in range(10)],
        "M2": [f"G{j}" for j in range(10, 20)],
    }
    bundle = fit_bundle(
        df,
        task="classification",
        k=2,
        seed=42,
        mode="best",
        locked_gene_sets=gene_sets,
    )
    assert bundle["best_name"] is not None
    assert len(bundle["locked_gene_sets"]) == 2
    assert all(c.startswith("module__") for c in bundle["input_columns"])

    bpath = tmp_path / "model.pkl"
    save_bundle(bundle, bpath)
    manifest = (tmp_path / "model.json").read_text()
    assert '"best_name"' in manifest
    assert '"n_locked_gene_sets": 2' in manifest
    loaded = load_bundle(bpath)
    one = df.iloc[[0]].drop(columns=["target"])
    pred = predict_bundle(loaded, one)
    assert {"core", "best", "consensus", "predicted_class"} <= set(pred.columns)
    assert len(pred) == 1


def test_prep_parsers_and_paired_featurecounts(tmp_path: Path):
    qdir = tmp_path / "quant"
    for sid, t1, t2 in [("S1", 10, 4), ("S2", 20, 6)]:
        sd = qdir / sid
        sd.mkdir(parents=True)
        pd.DataFrame(
            {
                "Name": ["T1", "T2"],
                "Length": [1000, 800],
                "EffectiveLength": [900, 700],
                "TPM": [100.0, 50.0],
                "NumReads": [t1, t2],
            }
        ).to_csv(sd / "quant.sf", sep="\t", index=False)
    tx2gene = pd.DataFrame({"transcript": ["T1", "T2"], "gene": ["G1", "G1"]})
    salmon = parse_salmon_quant(qdir, sample_ids=["S1", "S2"], tx2gene=tx2gene)
    assert list(salmon.columns) == ["S1", "S2"]
    assert list(salmon.index) == ["G1"]
    assert salmon.loc["G1", "S1"] == 14 and salmon.loc["G1", "S2"] == 26

    fc = tmp_path / "featureCounts.txt"
    fc.write_text(
        "# Program:featureCounts v2.0.6\n"
        "Geneid\tChr\tStart\tEnd\tStrand\tLength\tS1.bam\tS2.bam\n"
        "G1\tchr1\t1\t100\t+\t100\t5\t7\n"
        "G2\tchr1\t200\t300\t-\t100\t2\t0\n"
    )
    parsed = parse_featurecounts(fc, sample_ids=["S1", "S2"])
    assert list(parsed.columns) == ["S1", "S2"]
    assert parsed.loc["G1", "S2"] == 7

    sheet = pd.DataFrame(
        {
            "id": ["P1", "P1"],
            "sample_id": ["S1", "S2"],
            "visit": ["D0", "D7"],
            "r1": ["a_1.fq.gz", "b_1.fq.gz"],
            "r2": ["a_2.fq.gz", "b_2.fq.gz"],
        }
    )
    cmds = build_fastq_commands(sheet, tmp_path / "fq", "star", None, None, 2)
    assert any("-p --countReadPairs" in c for c in cmds if c.startswith("featureCounts"))

    counts = pd.DataFrame(
        {
            "gene": ["G1", "G2"],
            "S1": [500, 0],
            "S2": [500, 0],
        }
    )
    table, _ = counts_to_table(counts, sheet, min_cpm=1.0)
    assert len(table) == 1
    assert any(c == "gene__G1" for c in table.columns)
