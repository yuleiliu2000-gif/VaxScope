# VaxScope

**Leakage-guarded, sub-second cross-cohort vaccine antibody prediction, durability modeling and multi-omics biological validation.**

[![Version](https://img.shields.io/badge/version-0.2.0-007b71)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python](https://img.shields.io/badge/python-%3E%3D3.10-32699c)](pyproject.toml)

[中文使用说明 (Chinese Guide)](docs/README_zh.md) · [Methods Overview](docs/Methods.md)

![VaxScope Architecture](docs/VaxScope.svg)

---

## Key Capabilities

1. **Batch-free within-sample rank-delta BTM encoding (`vaxscope score`)**: Converts paired day-0 and post-vaccination gene expression matrices into 0–1 within-sample percentile rank differences across Blood Transcription Modules (BTMs) meeting a configurable coverage threshold (`>= 60%`), eliminating cross-platform scaling artefacts without fitting batch proxies on test cohorts.
2. **Leakage-guarded grouped holdout (`study`, `assay_platform`, `vaccine_platform`, `virus`)**: Automatically purges overlapping studies from training folds and restricts median imputation, scaling, and univariate *F*-statistic Top-*k* selection strictly to training data. Automated unit tests verify bit-identical out-of-fold predictions when outer test labels are flipped.
3. **Sub-second decoupled dual-view engine (`vaxscope fast`)**: Averages a clinical-only view and a clinical + top-10 BTM joint view (each blending `Ridge(alpha=50)` / `LogisticRegression(C=0.02)` with 32 `ExtraTrees` learners, `min_samples_leaf=5`, single-threaded) without noisy inner model search.
4. **Baseline-anchored fold-change regression (`--anchor <col>`)**: Models fold-change residuals ($\Delta = y_{\text{post}} - y_{\text{pre}}$) and restores $\hat{y}_{\text{post}} = y_{\text{pre}} + \hat{\Delta}$ at inference—eliminating baseline regularization shrinkage and tree boundary truncation in cohorts with continuous pre-existing immunity (e.g., seasonal influenza HAI). Omit `--anchor` (Direct mode) for antigen-naive or assay-floor/ceiling-censored cohorts (e.g., primary SARS-CoV-2 mRNA or ceiling-truncated MMR IgG).
5. **Multi-family benchmark & orthogonal multi-omics validation (`vaxscope benchmark`, `vaxscope evidence`)**: Supports 7-learner nested CV comparisons and Benjamini–Hochberg–adjusted hypergeometric enrichment testing across external scRNA-seq, ATAC-seq and bulk RNA-seq evidence tables.

---

## Installation

Python 3.10–3.12 is recommended.

```bash
git clone https://github.com/yuleiliu2000-gif/VaxScope.git
cd VaxScope
python -m venv .venv
source .venv/bin/activate
python -m pip install .
```

Verify installation and run the unit test suite:

```bash
vaxscope --version
python -m unittest discover -s tests -v
```

---

## Quickstart

```bash
# 1. Run built-in synthetic demo (software verification only)
vaxscope demo --out results/demo

# 2. Fast dual-view classification (grouped leave-one-study-out)
vaxscope fast results/demo/synthetic.csv --task classification --out results/fast_cls

# 3. Fast dual-view quantitative titre regression (Direct mode, e.g., naive/LOD RNA-seq)
vaxscope fast measured.csv --task regression --out results/fast_direct

# 4. Baseline-anchored titre regression (continuous pre-existing immunity, e.g., Flu HAI)
vaxscope fast measured.csv --task regression --anchor clinical__base --out results/fast_anchored

# 5. Ultra-fast linear-only mode (~15-30 ms per 9-fold run)
vaxscope fast measured.csv --task regression --anchor clinical__base --linear-only --out results/fast_linear

# 6. Compute batch-free within-sample D7 - D0 BTM rank-delta scores
vaxscope score --baseline d0.csv --followup d7.csv --modules modules.csv --out results/btm

# 7. Run 7-learner nested benchmark across study / platform / route / virus axes
vaxscope benchmark measured.csv --axis assay_platform --learners all --out results/bench_platform

# 8. Orthogonal multi-omics enrichment audit (BH-corrected hypergeometric test)
vaxscope evidence --modules modules.csv --evidence evidence.csv --out results/multiomics
```

> **Note**: Synthetic demo outputs are strictly for software testing and must never be reported as biological findings. Always keep participant-level input tables and `predictions.csv` outside public repositories.

---

## Benchmark Summary (9-Study Seasonal Influenza LOSO, *n* = 246)

Evaluated across 9 independent ImmPort seasonal influenza TIV studies (738 participant–strain pairs across H1, H3 and B) under identical training-only features and single-threaded CPU execution:

| Workflow | Regression Mean MAE (log₂ HAI) | Reg. 9-Fold Wall Time | Classification Mean Brier | Cls. Mean AUROC | Cls. 9-Fold Wall Time |
|---|---:|---:|---:|---:|---:|
| **VaxScope 0.2.0** | **1.4615** | **0.45 s** | **0.2129** | **0.7645** | **0.53 s** |
| `randomForest` | 1.5325 | 17.74 s | 0.2211 | 0.6768 | 6.89 s |
| `glmnet` | 1.5375 | 0.22 s | 0.2202 | 0.7217 | 0.30 s |
| `AutoML-7 (SIMON-style)` | 1.5503 | 57.67 s | 0.2200 | 0.7120 | 30.31 s |
| `gbm` | 1.5714 | 5.48 s | 0.2151 | 0.7135 | 5.98 s |
| `LightGBM` | 1.5765 | 4.60 s | 0.2165 | 0.7101 | 5.06 s |
| `XGBoost` | 1.5812 | 20.24 s | 0.2231 | 0.7187 | 11.42 s |
| `PLS (mixOmics)` | 1.7999 | 0.94 s | 0.2555 | — | 1.76 s |

- **Cross-platform microarray holdout (4 platforms)**: `VaxScope` beats anchored Clinical on **4/4 platforms** (+0.0354 MAE, 95% CI [+0.0175, +0.0534]).
- **Cross-route transfer (TIV → LAIV, *n* = 27)**: beats Clinical on **3/3 strains** (H1 2.766 → 2.555, H3 2.638 → 2.462, B 1.352 → 1.234).
- **Cross-vaccine durability (6 Cortese *Nat. Immunol.* 2025 cohorts, LOCO, *n* = 145)**: mean AUROC **0.719** vs Random Forest **0.643** (**5/6 wins**).

---

## Input Table Schema

Input CSV files must be UTF-8 encoded with one unique row per participant (`id`), homogeneous `assay`, `tissue`, `endpoint`, and `predict_day < outcome_day`:

| Column / Prefix | Description |
|---|---|
| `id`, `study` | Globally unique participant ID and independent study/cohort identifier |
| `assay_platform`, `vaccine_platform`, `virus` | Required when holding out along the corresponding `--axis` |
| `assay`, `tissue`, `endpoint` | Comparable antibody assay (e.g., `HAI`), tissue (`PBMC`), and locked endpoint ID |
| `predict_day`, `outcome_day` | Numeric sampling day and serological outcome day (`predict_day < outcome_day`) |
| `label_source`, `target` | `measured` (or `synthetic` for demos); binary `{0, 1}` or continuous numeric outcome |
| `clinical__*` | Baseline clinical covariates (e.g., `clinical__age`, `clinical__female`, `clinical__base`) |
| `module__*` | Paired within-sample BTM rank-delta scores (e.g., output from `vaxscope score`) |

Each `vaxscope fast` run writes `benchmark.csv` (equal-weighted group means), `by_group.csv` (per-holdout metrics), `predictions.csv`, `timing_and_modules.csv`, and `run.json` (complete software/configuration provenance).

---

## Citation & License

VaxScope is released under the [MIT License](LICENSE). If you use VaxScope in published research, please cite `CITATION.cff`:

```bibtex
@software{liu2026vaxscope,
  author  = {Liu, Yulei},
  title   = {VaxScope: a leakage-guarded, sub-second framework for cross-cohort vaccine antibody prediction, durability modeling and multi-omics interpretation},
  version = {0.2.0},
  year    = {2026},
  url     = {https://github.com/yuleiliu2000-gif/VaxScope}
}
```
