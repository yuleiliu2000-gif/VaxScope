# VaxScope

[![Version](https://img.shields.io/badge/version-0.5.0-007b71.svg)](pyproject.toml)
[![Python](https://img.shields.io/badge/python-3.10--3.12-32699c.svg)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/license-MIT-5f7382.svg)](LICENSE)

[中文使用指南](docs/README_zh.md) · [Methods](docs/Methods.md) · [Multi-Omics Guide](docs/Omics.md) · [Download ZIP](https://github.com/yuleiliu2000-gif/VaxScope/archive/refs/heads/main.zip) · [Citation](CITATION.cff) · [MIT License](LICENSE)

**VaxScope** is an open-source Python framework for cross-cohort vaccine antibody prediction, immune-durability modeling, single-subject (`n = 1`) projection, and independent multi-omics interpretation. It is designed as an **RNA-only primary workflow** with optional baseline-titre anchoring (`--anchor`) and clinical covariates (`clinical__*`), standardizing systems-vaccinology analysis from raw FASTQ/count tables through leakage-guarded held-out evaluation and portable model deployment.

**Version 0.5.0** requires Python 3.10 or newer. All worked examples in this repository generate synthetic inputs locally — no patient data, pretrained clinical weights, GPU, or server account is required. VaxScope is a research evaluation framework and does not provide individual clinical advice.

<p align="center">
  <img src="docs/images/flowchart.png" alt="VaxScope v0.5.0 workflow flowchart" width="96%">
</p>

---

## Quick start (fastest path)

### 1) Install

```bash
# from the repository root (Python 3.10–3.12)
python -m pip install .
# optional: plotting + bigWig + Hi-C support
python -m pip install ".[omics]"
```

### 2) Run the complete synthetic demo (one command)

```bash
python examples/unified_v05_demo.py --out results/v05_demo \
  --plot results/v05_demo/summary.png \
  --samples-plot results/v05_demo/samples.png
```

Expected console highlights (seed 42):

```text
Prep: 144 participants x 160 genes; Tier-1 BTM pass: 10/10; FASTQ dry-run cmds: 12
3-Tier Labels: High=53, Low=54, Excluded 2-4x=37 (evaluable=True)
Top Tier-3 Module Annotation: MC2 -> GO:Type_I_Interferon_Signaling (BH q=1.158e-14)
Locked n=1 (S6_P01, true=High): Core P(High)=0.6529 | Consensus P(High)=0.7982 | Votes=7/7 | Class=High | 17.3 ms
```

Key results from that run:

| Task | Baseline | Core | Best | Consensus |
|---|---:|---:|---:|---:|
| RNA-only High/Low LOSO AUROC | 0.5000 | 0.9866 | 0.9761 | 0.9892 |
| RNA-only High/Low LOSO Brier | 0.2535 | 0.0520 | 0.0535 | 0.0474 |
| Peak regression direct MAE | 1.3756 | 1.0237 | — | — |
| Peak regression anchored MAE (`--anchor`) | 1.0441 | 0.4906 | — | 0.4824 |

Files written to `results/v05_demo/`: `summary.png`, `samples.png`, `sample_predictions.csv`, `loso_classification_summary.csv`, `loso_regression_summary.csv`, `n1_prediction.csv`, `module_annotations.csv`.

### 3) Minimal CLI workflow (`demo` → `fit` → `predict`)

```bash
vaxscope demo --out results/demo
vaxscope fit results/demo/synthetic.csv --task classification --mode all --out results/bundle
head -n 2 results/demo/synthetic.csv > results/one_subject.csv
vaxscope predict results/one_subject.csv --model results/bundle/vaxscope_model.pkl --out results/pred_n1
```

Expected output:
- `demo`: `clinical` AUROC **0.4769** / Brier **0.2530**; `selected_RNA` AUROC **0.7465** / Brier **0.2121**.
- `fit`: `Saved locked classification bundle (10 features, n=144)`.
- `predict`: `core = 0.3272`, `consensus = 0.1686`, `consensus_votes_high = 0/7`, `predicted_class = Low`.

> Synthetic demos verify installation and pipeline integrity only; they have no biological interpretation. For real data see [Section 6](#6-bring-your-own-data), and for every option see [Section 5](#5-complete-cli-parameter-reference).

---

## Contents

1. [Feature overview: built-in and optional](#1-feature-overview-built-in-and-optional)
2. [Installation](#2-installation)
3. [Detailed synthetic demo and example figures](#3-detailed-synthetic-demo-and-example-figures)
4. [Core workflow in detail](#4-core-workflow-in-detail)
5. [Complete CLI parameter reference](#5-complete-cli-parameter-reference)
6. [Bring your own data](#6-bring-your-own-data)
7. [Output files](#7-output-files)
8. [Python API and parameter reference](#8-python-api-and-parameter-reference)
9. [Worked command-line examples](#9-worked-command-line-examples)
10. [Optional multi-omics analyses and plots](#10-optional-multi-omics-analyses-and-plots)
11. [Companion study: validation and benchmark summary](#11-companion-study-validation-and-benchmark-summary)
12. [Reproducibility, testing and environment](#12-reproducibility-testing-and-environment)
13. [Limitations and responsible use](#13-limitations-and-responsible-use)
14. [Troubleshooting](#14-troubleshooting)
15. [Citation and license](#15-citation-and-license)

---

## 1. Feature overview: built-in and optional

### 1.1 Built-in capabilities (base installation)

The base installation (`pip install .`) requires only NumPy, pandas, SciPy, scikit-learn and threadpoolctl.

| Area | What is implemented | Main entry point |
|---|---|---|
| **End-to-end ingestion** | FASTQ sample sheet → reproducible `fastp` + `Salmon` or `STAR`/`featureCounts` commands; paired-end `-p --countReadPairs` for featureCounts; parsing of `quant.sf` (optional `--tx2gene`) and `featureCounts.txt`; precomputed gene × sample count/TPM matrix input | `vaxscope prep` |
| **Expression normalization** | Gene-symbol aggregation, library-size CPM normalization, low-expression filtering (`<1 CPM` in fewer than `--min-samples` samples), within-sample fractional percentile ranks, paired baseline/follow-up Δ-rank encoding | `vaxscope prep`, `vaxscope score` |
| **Three-tier module engineering** | Tier 1 prior Blood Transcription Modules (`module__*`), Tier 2 fold-locked single-sample unsupervised clusters (`sclust__SC*`), Tier 3 fold-locked multi-sample co-expression modules (`mclust__MC*`); complete-linkage clustering with a hard 150-gene cap and low-expression/low-rank filtering | `vaxscope.modules`, `examples/`, `prep --modules` |
| **Automated annotation** | One-sided hypergeometric enrichment against GO BP / Reactome / BTM libraries; Benjamini–Hochberg FDR over the **full** module × term test grid (including 0/1-gene overlaps), then overlap filtering | `annotate_modules`, `vaxscope evidence` |
| **Response labels** | 3-tier high/low responder labels: High ≥4× fold-change, Low <2×, intermediate 2–4× excluded; returns counts and evaluability status/reason | `make_response_labels` |
| **Modeling** | Classification and continuous regression (peak titre, durability); **Core** (regularized linear + ExtraTrees 50/50), **Best** (inner-CV 7-family selection), **Consensus** (7-family aggregation); nested inner-CV refits preprocessing and `SelectKBest` inside every inner split | `vaxscope.engine`, `vaxscope fit`, `vaxscope rna`, `vaxscope fast`, `vaxscope benchmark` |
| **Leakage-guarded validation** | Grouped holdout by study, assay platform, vaccine platform or virus; within-study repeated CV; all imputation, scaling, module discovery and feature selection fit strictly inside outer training folds | `vaxscope core/engine/rna/fast/benchmark` |
| **Locked deployment** | Portable `.pkl` + `.json` bundle from `fit`; zero-refit cohort or single-subject (`n = 1`) prediction; locked `best_name` and optional gene sets for raw-gene scoring | `vaxscope fit`, `vaxscope predict` |
| **Independent multi-omics** | Paired differential contrasts, directional gene-set enrichment, multi-layer gene concordance, bigWig browser tracks, strand-oriented TSS accessibility profiles and `.hic` contact matrices; decoupled from model fitting | `vaxscope omics`, `vaxscope evidence` |
| **Reproducible CLI/API** | Synthetic demo, tested CLI examples, `run.json` manifests, Python API and automated test suite | `vaxscope demo`, `tests/` |

### 1.2 Optional capabilities (on-demand switches or optional dependencies)

| Optional capability | How to enable | Notes |
|---|---|---|
| **Modeling mode** | `fit --mode core｜best｜consensus｜all` | Default is `all`; `core` is the fastest sub-second engine; `best` and `consensus` use the 7-family bank |
| **Baseline anchoring** | `fit --anchor <column>` or `fast --anchor <column>` | Models post-pre residual and adds baseline back at inference; recommended only when pre-titre is measured on the same scale. Default is direct RNA-only regression |
| **Clinical compatibility mode** | `fit --use-clinical` with `clinical__*` columns; `vaxscope fast` dual-view comparison | Off by default; keep RNA-only as the primary analysis |
| **Locked gene sets / raw-gene `n = 1` scoring** | `fit --gene-sets <json/csv>` | Persists feature→member-gene maps; `predict` then accepts raw gene expression and ranks/scoring the locked sets on the fly |
| **Input backend** | `prep --counts <matrix>` or FASTQ with `--quantifier salmon｜star` | FASTQ execution requires `fastp` plus `salmon` or `STAR`/`featureCounts` on `PATH`; `--dry-run` exports only the auditable plan |
| **Filtering and visit pairing** | `prep --min-cpm`, `--min-samples`, `--baseline-visit`, `--followup-visit` | Defaults: 1.0 CPM, 1 sample, D0, D7 |
| **Split and learner selection** | `--axis`, `--k`, `--seed`, `--folds`, `--repeats`, `--learners`, `--linear-only` | `benchmark --learners` accepts a comma-separated subset of the built-in 7 families |
| **Multi-omics panels and plots** | `omics --analyses`, `--plots`, `--formats`; `--track`, `--sites`, `--region`, `--assembly`, `--hic`, `--resolution`, `--normalization` | Statistical panel selection does not require plotting extras; plotting requires `matplotlib`, browser requires `pyBigWig`, Hi-C requires `hictkpy` |
| **Optional extras** | `pip install ".[omics]"` | Installs `matplotlib`, `pyBigWig`, `hictkpy`; some genome demo paths may also use `pyarrow` |

### 1.3 What is not bundled

- Pretrained clinical models or individual clinical recommendations;
- Prospective/clinical-outcome validation;
- GPU acceleration or survival/time-to-event models;
- Automatic download of public cohorts;
- The external 10-workflow benchmarking scripts used in the companion manuscript (those are study-specific scripts; `vaxscope benchmark` compares the built-in learner families);
- Multi-omics analyses do **not** automatically refit or update predictive models.

---

## 2. Installation

Python 3.10–3.12 is recommended. Clone the repository or extract the [source ZIP](https://github.com/yuleiliu2000-gif/VaxScope/archive/refs/heads/main.zip).

**macOS or Linux**

```bash
git clone https://github.com/yuleiliu2000-gif/VaxScope.git
cd VaxScope
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
vaxscope --version
```

**Windows PowerShell**

```powershell
git clone https://github.com/yuleiliu2000-gif/VaxScope.git
Set-Location VaxScope
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install .
vaxscope --version
```

Expect `vaxscope 0.5.0`. Core dependencies are NumPy, pandas, SciPy, scikit-learn and threadpoolctl (see [pyproject.toml](pyproject.toml)). For plotting, bigWig tracks and `.hic` contact matrices:

```bash
python -m pip install ".[omics]"
```

Some local genome examples may additionally use `pyarrow` (for example `python -m pip install "pyarrow>=19,<23"`).

---

## 3. Detailed synthetic demo and example figures

The unified demo chains count-matrix `prep` + FASTQ dry-run plan → 3-tier modules and BH-FDR annotation → 6-study LOSO classification and direct/anchored regression across `core`/`best`/`consensus` → locked `n = 1` subject prediction:

```bash
python examples/unified_v05_demo.py --out results/v05_demo \
  --plot results/v05_demo/summary.png \
  --samples-plot results/v05_demo/samples.png
```

Omit `--plot` / `--samples-plot` on base-only installations without Matplotlib. Actual output with seed 42 (synthetic 6-study paired D0/D7 count cohort, $n = 144$ participants × 160 genes):

```text
1. Prep: 144 participants x 160 genes; Tier-1 BTM pass: 10/10; FASTQ dry-run cmds (3 subjects): 12
2. 3-Tier Labels (>=4x High / <2x Low): High=53, Low=54, Excluded 2-4x=37 (evaluable=True)
3. Top Tier-3 Module Annotation: MC2 -> GO:Type_I_Interferon_Signaling (overlap=12/12, BH q=1.158e-14)
6. Locked Single-Subject (n=1) Inference (S6_P01, true=High):
   Core P(High)=0.6529 | Consensus P(High)=0.7982 | Votes=7/7 | Class=High | Latency=17.3 ms
```

| Task & Mode | Model | AUROC ↑ | Brier ↓ | MAE ↓ (log₂ HAI) | Spearman ρ ↑ |
|---|---|---:|---:|---:|---:|
| RNA-only High/Low LOSO | `baseline` | 0.5000 | 0.2535 | — | — |
| RNA-only High/Low LOSO | `core` | **0.9866** | 0.0520 | — | — |
| RNA-only High/Low LOSO | `best` (7-family) | 0.9761 | 0.0535 | — | — |
| RNA-only High/Low LOSO | `consensus` (7-family) | **0.9892** | **0.0474** | — | — |
| Peak Regression (Direct) | `baseline` / `core` | — | — | 1.3756 / **1.0237** | — / **0.6188** |
| Peak Regression (`--anchor`) | `baseline` / `core` / `consensus` | — | — | 1.0441 / 0.4906 / **0.4824** | 0.6406 / 0.9100 / **0.9100** |

<p align="center">
  <img src="docs/images/example_demo_summary.png" alt="VaxScope v0.5.0 synthetic end-to-end demo output" width="96%">
</p>
<p align="center">
  <img src="docs/images/example_sample_predictions.png" alt="Example-sample predictions and single-subject latency from a locked VaxScope bundle" width="96%">
</p>

> **Note:** Synthetic demo metrics verify installation and pipeline integrity only and carry no biological interpretation.

---

## 4. Core workflow in detail

### 4.1 Data ingestion (`vaxscope prep`)

`prep` accepts a sample sheet with columns `id`, `sample_id`, `visit`, plus either `r1`/`r2` FASTQ paths or a count column. Two routes are supported:

1. **FASTQ route** (no `--counts`): builds a `fastp` + `Salmon` or `STAR`/`featureCounts` script, writes `run_fastq_pipeline.sh` and `prep_plan.json`, and either stops at `--dry-run` or executes the commands, then parses `quant.sf` (optionally aggregated via `--tx2gene`) or `featureCounts.txt` into `counts_matrix.csv`.
2. **Count/TPM route** (`--counts <csv>`): skips alignment and feeding the matrix directly into the same downstream normalization.

Downstream:
- Gene symbols are aggregated, CPM-normalized and filtered (`--min-cpm`, `--min-samples`);
- Technical replicates for the same `(id, visit)` are averaged;
- When both baseline and follow-up visits exist, participant-level `Δrank` features are constructed; otherwise within-visit percentile-rank features are used;
- With `--modules`, Tier-1 BTM coverage QC (`coverage.csv`) and module scores are added;
- Output is a participant-level `modeling_table.csv` ready for `fit`/`predict`.

### 4.2 Three-tier modules, scoring and annotation

- **Tier 1 — prior BTMs** (`module__*`): predefined sets passing coverage ≥60% and ≥5 observed genes; scored as the mean member rank (or paired Δ-rank).
- **Tier 2 — single-sample clusters** (`sclust__SC*`): label-free clustering inside each training fold; cross-sample co-clustering affinity is clustered by complete linkage into locked sets, with hard maximum 150 genes per module.
- **Tier 3 — multi-sample co-expression** (`mclust__MC*`): training-fold gene–gene Pearson distance clustered by complete linkage into locked co-expression modules, under the same 150-gene cap.
- **Annotation** (`annotate_modules`): one-sided hypergeometric tests against GO/Reactome/BTM libraries; BH FDR is computed over the full module × term grid before overlap filtering.
- **Standalone scoring/evidence**: `vaxscope score` for module scoring from baseline/follow-up tables; `vaxscope evidence` for gene-set overlap with global BH FDR.

### 4.3 Modeling, labels and validation

- **3-tier responder labels** (`make_response_labels`): High ≥4× fold-change, Low <2×, 2–4× excluded; configurable high/low fold and minimum per-class count (`min_per_class = 5`) with evaluability reasons.
- **Continuous outcomes**: peak titre (e.g. log₂ HAI, IgG, EC50/IC50) and durability; direct RNA-only by default, optional `--anchor <baseline column>` for residual baseline anchoring.
- **Engines**:
  - `core`: 50/50 ensemble of L2-regularized logistic/ridge and 32 ExtraTrees (`min_samples_leaf=5`);
  - `best`: inner-CV selection among the 7-family learner bank (Brier for classification, MAE for regression), with preprocessing and `SelectKBest` refit inside every inner split;
  - `consensus`: 7-family mean probability + majority vote (`≥4/7` High) for classification, or median prediction for regression.
- **Leakage guards**: median imputation, variance filtering, standardization, Tier-2/Tier-3 unsupervised discovery and Top-$k$ $F$-statistic selection are fit strictly inside training folds; grouped holdout can purge by study, assay platform, vaccine platform or virus.
- **Metrics**: AUROC, AUPRC, Brier, MAE, RMSE, Spearman correlation, ranking AUC and expected calibration error (ECE).

### 4.4 Locked deployment and raw-gene `n = 1`

`vaxscope fit` saves a versioned `.pkl` bundle plus a human-readable `.json` manifest containing locked feature columns, preprocessing steps, `best_name`, fitted models and optional locked gene sets. `vaxscope predict` performs zero-refit prediction on a full cohort or a single subject (`n = 1`). If raw gene columns are supplied and locked gene sets are stored, VaxScope ranks genes within each subject and scores each locked gene set on the fly; pre-scored feature tables are faster (companion study median ~44 ms/subject; raw-gene scoring median ~4.1 s/subject).

### 4.5 Continuous, compatibility and benchmark commands

- `vaxscope rna`: RNA-only continuous prediction; grouped holdout (`--axis study|assay_platform|vaccine_platform|virus`) or within-study repeated CV (`--axis within --folds 5 --repeats 5`).
- `vaxscope fast`: decoupled clinical-only vs joint clinical+RNA benchmark (compat mode), with optional `--anchor` and `--linear-only`.
- `vaxscope benchmark`: nested inner-LOSO comparison across learner families and feature blocks; choose `--learners`.
- `vaxscope demo`: synthetic 6-study dataset for pipeline verification.

### 4.6 Independent multi-omics

`vaxscope omics` supports paired differential contrasts (`--paired`), precomputed effects (`--effects`), module enrichment (`--sets`), multi-layer gene concordance (`joint`), bigWig browser tracks (`browser`), TSS-strand-aware accessibility profiles (`profile`) and local `.hic` contact matrices (`hic`). Optional plotting panels: `volcano`, `dot`, `scatter`, `cluster`, `browser`, `profile`, `hic`; formats: `pdf`, `png`, `svg`. See [docs/Omics.md](docs/Omics.md) for input assumptions and statistical caveats.

---

## 5. Complete CLI parameter reference

**Global rules for every command**

- `vaxscope --version` prints the version; `vaxscope <command> --help` prints help.
- `--out <dir>` is **required for every subcommand** and must be a **new or empty** directory; the CLI rejects a non-empty existing directory.
- Inputs are UTF-8 CSV with a header row. One row per participant per run; `id` must be unique.
- `--axis` accepts `study`, `assay_platform`, `vaccine_platform`, `virus`; `rna` additionally accepts `within`.
- `--task` accepts `classification` or `regression`; `--k` is the number of top features kept by `SelectKBest`; `--seed` controls all random state.
- Unless stated otherwise, `predict_day` must be numerically smaller than `outcome_day`, and each run must contain exactly one `assay`, `tissue`, `endpoint`, `predict_day` and `outcome_day`.

### 5.1 Global options

| Option | Required | Default | Meaning |
|---|---|---|---|
| `--version` | no | — | Print `vaxscope 0.5.0` and exit (top-level command only). |
| `-h`, `--help` | no | — | Show command help (works at top level and on every subcommand). |
| `--out <dir>` | **yes** (all subcommands) | — | Output directory; must be new or empty. |
| `<csv>` (positional) | **yes** for `fit`, `predict`, `rna`, `fast`, `benchmark` | — | Input CSV path. |

### 5.2 `vaxscope prep` — FASTQ / count matrix → modeling table

Sample sheet requires `id`, `sample_id`, `visit` and either `r1` (FASTQ; `r2` optional for paired-end) or a count column matched by `--counts`. Use `--counts` to skip alignment.

| Option | Required | Default | Meaning |
|---|---|---|---|
| `--samples <csv>` | **yes** | — | Sample sheet with `id,sample_id,visit` and FASTQ or count metadata. |
| `--counts <csv>` | no | `None` | Precomputed gene × sample count/TPM matrix; if supplied, skips FASTQ alignment and uses this matrix. |
| `--quantifier {salmon,star}` | no | `salmon` | FASTQ quantification backend when `--counts` is omitted. |
| `--index <path>` | no | `None` | Salmon or STAR index directory; required for actual FASTQ execution (dry-run writes a placeholder if absent). |
| `--gtf <path>` | no | `None` | Gene annotation GTF for STAR/featureCounts; required for actual `star` execution. |
| `--modules <csv>` | no | `None` | CSV with `module,gene` columns; adds Tier-1 module scores and `coverage.csv`. |
| `--tx2gene <csv/tsv>` | no | `None` | Transcript-to-gene table for aggregating Salmon `quant.sf` (Salmon only); CSV/TSV with transcript/gene columns or first two columns. |
| `--min-coverage <float>` | no | `0.6` | Minimum fraction of module member genes observed in the data (used with `--modules`). |
| `--min-cpm <float>` | no | `1.0` | Drop genes with CPM below this threshold in fewer than `--min-samples` samples (set `0` to disable). |
| `--min-samples <int>` | no | `1` | Minimum number of samples with `CPM ≥ --min-cpm` required to keep a gene. |
| `--baseline-visit <label>` | no | `D0` | Baseline visit label for paired Δ-rank features. |
| `--followup-visit <label>` | no | `D7` | Follow-up visit label; if only one visit exists, that visit is scored directly. |
| `--threads <int>` | no | `4` | Thread count passed to `fastp`, Salmon, STAR and featureCounts. |
| `--dry-run` | no | off | Write `run_fastq_pipeline.sh` and `prep_plan.json` without executing FASTQ commands. |

Outputs: `modeling_table.csv`; optional `counts_matrix.csv`, `coverage.csv`; `run_fastq_pipeline.sh`, `prep_plan.json` when FASTQ mode is used.

### 5.3 `vaxscope score` — standalone module scoring

| Option | Required | Default | Meaning |
|---|---|---|---|
| `--modules <csv>` | **yes** | — | CSV with `module,gene` membership. |
| `--followup <csv>` | **yes** | — | Participant × gene matrix for the follow-up/single visit. |
| `--baseline <csv>` | no | `None` | Optional paired baseline matrix; when given, scores are `followup rank − baseline rank`. Must have identical IDs and gene columns. |
| `--min-coverage <float>` | no | `0.6` | Minimum fraction of module genes observed to score the module. |

Outputs: `scores.csv` (participant × `module__*`), `coverage.csv` (module total/observed/coverage/eligible). Currently this path checks coverage only; use `score_gene_sets` if you also need a `min_genes` filter.

### 5.4 `vaxscope fit` — fit and save a locked bundle

| Option | Required | Default | Meaning |
|---|---|---|---|
| `<csv>` | **yes** | — | Modeling table with `id` (recommended), `target`, and feature columns. At least one of `module__*`, `sclust__*`, `mclust__*`, `gene__*` is required. |
| `--task {classification,regression}` | no | `classification` | Task type; classification requires both classes. |
| `--mode {core,best,consensus,all}` | no | `all` | `core` fits only Core; `best` adds 7-family inner-CV selection; `consensus` adds 7-family consensus; `all` adds both. |
| `--k <int>` | no | `10` | Number of features retained by `SelectKBest` (clipped to available feature count). |
| `--seed <int>` | no | `42` | Random seed for trees, models and inner CV. |
| `--anchor <column>` | no | `None` | Regression only: baseline column used as residual anchor (`target − anchor`); ignored for classification. |
| `--use-clinical` | no | off | Include `clinical__*` columns as model features. |
| `--gene-sets <json/csv>` | no | `None` | Locked gene-set mapping for raw-gene prediction: JSON `{feature: [genes]}` or CSV with `feature,genes` (`;`-separated). |

Outputs: `vaxscope_model.pkl` (full bundle) and `vaxscope_model.json` (human-readable metadata: selected features, `best_name`, inner-CV losses, locked gene-set keys, task, seed, etc.).

### 5.5 `vaxscope predict` — cohort or `n = 1` prediction

| Option | Required | Default | Meaning |
|---|---|---|---|
| `<csv>` | **yes** | — | New subject(s) with the locked feature columns, **or** raw gene columns when the bundle contains locked gene sets. `id` is optional (row numbers are used if absent); `target` is not required. |
| `--model <pkl>` | **yes** | — | Locked bundle from `vaxscope fit`. |
| `--out <dir>` | **yes** | — | Output directory. |

Output `predictions.csv` includes `id`, `core`, 7-family member predictions (when present), `consensus`, `consensus_votes_high`, `predicted_class` (classification) or median consensus (regression), and `best` when the bundle has a selected learner. Classification probability threshold is fixed at `0.5`; votes count members with probability `≥0.5`.

### 5.6 `vaxscope rna` — RNA-only continuous prediction

| Option | Required | Default | Meaning |
|---|---|---|---|
| `<csv>` | **yes** | — | One endpoint with `module__*` or `gene__*` features. Required columns: `id`, `study`, the `--axis` column, `target`, `endpoint`, `predict_day`, `outcome_day`. |
| `--axis {study,assay_platform,vaccine_platform,virus,within}` | no | `study` | Grouped holdout axis, or `within` for single-study K-fold CV. `within` requires exactly one study and ≥2 groups are required for other axes. |
| `--folds <int>` | no | `5` | Number of CV folds for `--axis within` (must be 2–20). |
| `--repeats <int>` | no | `1` | Number of repeated CV runs for `--axis within` (1–20); `>1` is rejected outside `within`. |
| `--k <int>` | no | `10` | Top features selected by `SelectKBest(f_regression)` per fold. |
| `--seed <int>` | no | `42` | Random seed (also offsets per repeat). |

Outputs: `predictions.csv`, `by_fold.csv`, `selected.csv`, `benchmark.csv`, `run.json`. Baseline models reported: `mean`, `ridge_all`, `forest`, `ridge_top`, `vaxscope_rna`. `--repeats` only affects `within` CV.

### 5.7 `vaxscope fast` — dual-view clinical + RNA compatibility benchmark

| Option | Required | Default | Meaning |
|---|---|---|---|
| `<csv>` | **yes** | — | Input table requiring **both** `clinical__*` and `module__*` columns, plus metadata columns checked by `core.check` (`id`, `study`, `--axis` column, `target`, `endpoint`, `label_source`, `predict_day`, `outcome_day`, `assay`, `tissue`). |
| `--task {classification,regression}` | no | `classification` | Task type. |
| `--axis` | no | `study` | Grouped holdout axis (`study`, `assay_platform`, `vaccine_platform`, `virus`). |
| `--linear-only` | no | off | Disable ExtraTrees; use linear learners only for each view. |
| `--anchor <column>` | no | `None` | Regression only: baseline anchor column; rejected for classification. |
| `--k <int>` | no | `10` | Top features retained per fold. |
| `--seed <int>` | no | `42` | Random seed. |

Outputs: `benchmark.csv`, `by_group.csv`, `predictions.csv`, `timing_and_modules.csv`, `run.json`; reported models are `clinical`, `joint` (clinical features + RNA), and `blend` (equal-weight average of clinical and joint).

### 5.8 `vaxscope benchmark` — nested inner-LOSO learner comparison

| Option | Required | Default | Meaning |
|---|---|---|---|
| `<csv>` | **yes** | — | Table with `clinical__*`, plus at least one of `module__*`, `gene__*`, `cell__*`; optional `ref__*` (at most one) and `panel__*` (exactly 12 if present); plus the same metadata columns as `fast`. |
| `--task {classification,regression}` | no | `classification` | Task type. |
| `--axis` | no | `study` | Grouped holdout axis. |
| `--learners <list>` | no | `all` | `all` or comma-separated names. Classification: `logit,lda,nb,rf,extra,boost,mlp`. Regression: `ridge,enet,svr,rf,extra,boost,mlp`. Unknown names raise an error listing available learners. |
| `--k <int>` | no | `10` | Top features retained per fold. |
| `--seed <int>` | no | `42` | Random seed. |

Outputs include `benchmark.csv`, `by_group.csv`, `predictions.csv`, `choices.csv`, `module_selection.csv`, `module_frequency.csv`, `warnings.csv`, `run.json`.

### 5.9 `vaxscope demo` — synthetic benchmark

| Option | Required | Default | Meaning |
|---|---|---|---|
| `--axis` | no | `study` | Holdout axis for the synthetic 6-study dataset. |
| `--learners <list>` | no | `logit,lda` | Learner subset for the synthetic benchmark. |
| `--k <int>` | no | `10` | Top features retained per fold. |
| `--seed <int>` | no | `42` | Random seed. |

Writes `synthetic.csv` and benchmark outputs; `demo` accepts no input CSV.

### 5.10 `vaxscope evidence` — gene-set overlap enrichment

| Option | Required | Default | Meaning |
|---|---|---|---|
| `--modules <csv>` | **yes** | — | CSV with `module,gene` memberships. |
| `--evidence <csv>` | **yes** | — | CSV with `modality,contrast,gene,hit`; must include both hits (`hit=1`) and tested background (`hit=0`) for every `modality × contrast`. Hit-only lists are rejected. |

Output: `enrichment.csv` with per-contrast hypergeometric tests and global BH FDR.

### 5.11 `vaxscope omics` — optional multi-omics analyses and plots

| Option | Required | Default | Meaning |
|---|---|---|---|
| `--analyses <list>` | **yes** | — | Comma-separated subset of `differential,enrichment,joint,profile,browser,hic`. |
| `--plots <list>` | no | `none` | `none`, `all`, or comma-separated active panels: `volcano,dot,scatter,cluster,browser,profile,hic`; a panel requires its corresponding analysis. |
| `--formats <list>` | no | `pdf` | Comma-separated output formats: `pdf,png,svg`. |
| `--paired <csv>` | one of `--paired`/`--effects` for molecular analyses | `None` | `gene,layer,donor,before,after`; ≥3 independent donors with varying differences per gene/layer; two-sided one-sample t-test on paired differences. |
| `--effects <csv>` | one of `--paired`/`--effects` for molecular analyses | `None` | `gene,layer,effect,p`; precomputed effects from an upstream model; mutually exclusive with `--paired`. |
| `--sets <csv>` | **yes** for `enrichment`; optional for `joint` | `None` | `module,gene` sets for enrichment and optional joint highlighting/clustering. |
| `--alpha <float>` | no | `0.05` | FDR/effect-significance threshold; must be strictly between 0 and 1. |
| `--top <int>` | no | `20` | Maximum rows/genes shown/selected in dot/joint/cluster outputs; must be 2–100. |
| `--track <LABEL=file.bw>` | required for `browser`/`profile` | `[]` | Repeatable label=local bigWig track (up to 8; label starts with a letter). |
| `--sites <csv>` | required for `profile` | `None` | `gene,chrom,tss,strand` with zero-based TSS and `+`/`-` strand. |
| `--flank <int>` | no | `2000` | Bases on each side of TSS for profile windows. |
| `--bins <int>` | no | `80` | Number of profile bins; must be 2–5000. |
| `--region <chr:start-end>` | required for `browser` | `None` | Zero-based, half-open genomic interval. |
| `--assembly <name>` | **yes** when any of `browser`,`profile`,`hic` is requested | `None` | Shared genome build name for positional inputs. |
| `--hic <path>` | required for `hic` | `None` | Local `.hic` contact matrix file. |
| `--resolution <int>` | no | `5000` | Stored Hi-C resolution in bp. |
| `--normalization <name>` | no | `NONE` | `NONE` for raw counts, or stored normalization such as `KR`. |

Outputs vary by analysis: `effects.csv`, `enrichment.csv`, `correlations.csv`, `joint.csv`, `cluster.csv`, `browser.csv`, `profiles.csv`, `profile_mean.csv`, contact matrices and requested figure files, plus `run.json`. See [docs/Omics.md](docs/Omics.md) for input assumptions and statistical caveats.

---

## 6. Bring your own data

Prepare a UTF-8 CSV with one row per participant and one endpoint per run (for multiple strains, run one table per strain). Keep participant-level inputs and out-of-fold predictions private.

| Columns | Requirement |
|---|---|
| `id`, `study` | Globally unique participant ID and independent cohort/study ID. |
| Grouping column | Include `assay_platform`, `vaccine_platform` or `virus` when changing `--axis` from `study`. |
| `assay`, `tissue`, `endpoint` | Single constant value per run (required for `fast`/`benchmark`; `endpoint` required for `rna`). |
| `predict_day`, `outcome_day` | Constant numeric values per run; prediction must precede outcome (`predict_day < outcome_day`). |
| `label_source`, `target` | `measured` or `synthetic`; binary `{0,1}` for classification or finite continuous values (e.g. log₂ HAI) for regression. |
| RNA features | At least one family prefixed with `module__*`, `sclust__*`, `mclust__*` or `gene__*` (plus `cell__*` in `benchmark`). |
| Optional clinical / anchor | `clinical__*` columns are optional in `fit`/`predict` (`--use-clinical`); `--anchor <col>` enables residual baseline anchoring for regression. |
| Locked raw-gene scoring | A JSON mapping `{feature: [genes]}` or CSV with columns `feature,genes` (`genes` separated by `;`) via `fit --gene-sets`; `predict` input must contain those raw gene columns. |

For `prep`, the sample sheet requires `id,sample_id,visit` plus either `r1[,r2]` (FASTQ) or count columns in `--counts`; optional metadata columns are carried into the modeling table. For `score`, baseline/follow-up tables are participant × gene matrices; for `evidence`, both module and evidence tables must include the complete tested universe (hit-only lists without background are rejected).

---

## 7. Output files

| File | Description |
|---|---|
| `modeling_table.csv` | Participant-level metadata plus `gene__*`/`module__*`/`score` features from `prep`. |
| `counts_matrix.csv` | Gene × sample count matrix parsed from FASTQ quantifiers (or input counts). |
| `coverage.csv` | Per-module Tier-1 coverage/QC summary when `--modules` is supplied. |
| `run_fastq_pipeline.sh`, `prep_plan.json` | Auditable FASTQ plan and metadata from `prep` (dry-run safe). |
| `benchmark.csv` | Equal-weight mean across held-out groups (lower Brier/MAE/RMSE, higher AUROC/AUPRC/`ranking_auc` are better). |
| `by_group.csv` / `by_fold.csv` | Per-group / per-fold metrics and sample counts. |
| `predictions.csv` | Out-of-fold cohort predictions or locked `n = 1` predictions (`core`, 7-family members, `consensus`, `consensus_votes_high`, `predicted_class`). |
| `vaxscope_model.pkl` + `.json` | Portable locked bundle and human-readable manifest from `vaxscope fit`. |
| `run.json` | Software version, split axis, seed and exact CLI settings for reproducibility (evaluation/omics commands). |
| `scores.csv`, `choices.csv`, `module_selection.csv`, `module_frequency.csv`, `selected.csv`, `timing_and_modules.csv` | Module scores, model choices and selected-feature records from relevant commands. |
| `module_annotations.csv`, `enrichment.csv` | Module functional annotation and gene-set enrichment outputs (depending on entry point). |
| `omics` outputs | Contrast/enrichment/concordance tables, profile/contact CSVs and requested figure files. |

---

## 8. Python API and parameter reference

The CLI is a thin wrapper over these functions; use the Python API when you need to change module-discovery or labeling thresholds that are not exposed as CLI flags.

### 8.1 Module and gene-set functions (`vaxscope.modules`)

#### `score_gene_sets(rank_mat, gene_sets, prefix="module__", min_genes=5, min_coverage=0.6)`

| Parameter | Default | Meaning |
|---|---:|---|
| `rank_mat` | required | Participant × gene within-sample rank or Δ-rank matrix. |
| `gene_sets` | required | `{name: [genes]}` mapping (e.g. from `load_gmt`). |
| `prefix` | `"module__"` | Output column prefix. |
| `min_genes` | `5` | Minimum observed member genes required to score a set. |
| `min_coverage` | `0.6` | Minimum observed/declared gene fraction required to score a set. |

Returns `(scored_df, qc_df)` where `qc_df` has `module,total,observed,coverage,eligible`.

#### `fit_single_sample_modules(train_rank, train_base_rank=None, max_genes=1000, per_sample_k=8, n_modules=16, min_genes=5, seed=42, max_cluster_size=150, min_mean_rank=0.05)`

| Parameter | Default | Meaning |
|---|---:|---|
| `train_rank` | required | Training-fold participant × gene rank matrix (follow-up or single visit). |
| `train_base_rank` | `None` | Optional baseline rank matrix; if given, each sample is clustered on `(rank_D0, Δrank)`. |
| `max_genes` | `1000` | Maximum candidate genes retained per training fold. |
| `per_sample_k` | `8` | KMeans clusters per sample; effective `k = max(2, min(per_sample_k, n_genes // 5))`. |
| `n_modules` | `16` | Target number of locked shared modules. |
| `min_genes` | `5` | Minimum module size; smaller clusters are dropped. |
| `seed` | `42` | Random seed; sample `i` uses `seed + i`. |
| `max_cluster_size` | `150` | Hard maximum genes per module; larger clusters are recursively split. |
| `min_mean_rank` | `0.05` | Minimum mean rank to keep a candidate gene. |

Candidate-gene helper defaults: `max_genes=1200` (internal default; `fit_*` passes `1000`), `min_std=1e-8`, `min_mean_rank=0.05`. Requires enough candidates (`>= max(15, min_genes*2)`) and at least `max(2, min_genes)` genes for clustering.

#### `fit_multi_sample_modules(train_rank, max_genes=1000, n_modules=16, min_genes=5, max_cluster_size=150, min_mean_rank=0.05)`

| Parameter | Default | Meaning |
|---|---:|---|
| `train_rank` | required | Training-fold participant × gene rank matrix. |
| `max_genes` | `1000` | Candidate gene cap. |
| `n_modules` | `16` | Target module count. |
| `min_genes` | `5` | Minimum module size. |
| `max_cluster_size` | `150` | Hard cap per module. |
| `min_mean_rank` | `0.05` | Low-rank gene filter. |

Uses complete-linkage hierarchical clustering on Pearson correlation distance (`1 − r`); requires ≥4 training samples and ≥`max(15, min_genes*2)` candidate genes.

#### `single_sample_cluster_assignments(sample_profiles, n_clusters=8, seed=42)`

| Parameter | Default | Meaning |
|---|---:|---|
| `sample_profiles` | required | Array `(n_genes, d)`; `d=1` single visit, `d=2` paired `(rank_D0, Δrank)`. |
| `n_clusters` | `8` | Requested clusters; clipped to `max(2, min(n_clusters, n_genes // 5))`. |
| `seed` | `42` | KMeans random seed. |

#### `annotate_modules(modules, reference_sets, universe, min_overlap=2, top_n=3)`

| Parameter | Default | Meaning |
|---|---:|---|
| `modules` | required | `{module_name: genes}`. |
| `reference_sets` | required | `{term: genes}` (GO/Reactome/BTM); terms with <3 genes in the universe are skipped. |
| `universe` | required | Complete measured gene background. |
| `min_overlap` | `2` | Minimum overlap reported **after** global BH correction across the full module × term grid. |
| `top_n` | `3` | Maximum reported terms per module. |

#### `load_gmt(path)`

Parses a standard GMT file into `{set_name: set(genes)}`.

### 8.2 Engine and bundle functions (`vaxscope.engine`)

#### `make_response_labels(pre_titre, post_titre, high_fold=4.0, low_fold=2.0, already_log2=False, floor=None, min_per_class=5)`

| Parameter | Default | Meaning |
|---|---:|---|
| `pre_titre`, `post_titre` | required | Paired titres; numeric Series. |
| `high_fold` | `4.0` | High responder threshold (`≥ high_fold` fold-change). |
| `low_fold` | `2.0` | Low responder threshold (`< low_fold` fold-change). |
| `already_log2` | `False` | If True, inputs are log₂ titres and fold-change is computed as difference; otherwise ratio. |
| `floor` | `None` | Optional lower clipping value for pre/post titres before log-ratio calculation. |
| `min_per_class` | `5` | Minimum high and low counts required for `evaluable=True`. |

Returns `(labels, summary)`; labels are `1.0` High, `0.0` Low, `NaN` excluded; summary includes `n_valid`, `n_high`, `n_low`, `n_excluded_mid`, `evaluable`, `reason`.

#### `learner_pool(task, seed=42)`

Returns the 7-family learner bank: classification `logit, lda, nb, rf, extra, boost, mlp`; regression `ridge, enet, svr, rf, extra, boost, mlp`.

#### `compute_metrics(y_true, y_pred, task)` / `expected_calibration_error(y_true, y_prob, n_bins=5)`

Computes task metrics / binned expected calibration error (classification probabilities only).

#### `fit_predict_engines(xtr, ytr, xte, task="classification", k=10, seed=42, learners=None, vote_threshold=4, anchor_tr=None, anchor_te=None, inner_groups=None)`

| Parameter | Default | Meaning |
|---|---:|---|
| `xtr`, `ytr`, `xte` | required | Training features/target and held-out features. |
| `task` | `"classification"` | `classification` or `regression`. |
| `k` | `10` | Top-$k$ features via `SelectKBest`. |
| `seed` | `42` | Random seed. |
| `learners` | `None` | `None` = all 7 families, or a list subset. |
| `vote_threshold` | `4` | Number of ≥0.5 member probabilities needed for consensus High vote. |
| `anchor_tr`, `anchor_te` | `None` | Baseline arrays; when both supplied for regression, fits `y − anchor` and adds anchor back. |
| `inner_groups` | `None` | Optional group labels for grouped inner CV during `best` selection. |

Returns `(preds_dict, kept_feature_indices, best_name, mean_inner_loss)`.

#### `fit_bundle(frame, task="classification", k=10, seed=42, mode="core", anchor_col=None, use_clinical=False, feature_prefixes=("module__","sclust__","mclust__","gene__"), locked_gene_sets=None, inner_groups=None, locked_gene_set_min_genes=5, locked_gene_set_min_coverage=0.6)`

| Parameter | Default | Meaning |
|---|---:|---|
| `frame` | required | Modeling table; requires `target` and eligible feature columns. |
| `task` | `"classification"` | `classification` or `regression`. |
| `k` | `10` | Top-$k$ features kept in the bundle. |
| `seed` | `42` | Random seed. |
| `mode` | `"core"` (**API default**; CLI default `all`) | `core`, `best`, `consensus`, or `all`. |
| `anchor_col` | `None` | Regression baseline column for residual anchoring. |
| `use_clinical` | `False` | Include `clinical__*` columns. |
| `feature_prefixes` | `("module__","sclust__","mclust__","gene__")` | Prefixes recognized as RNA features. |
| `locked_gene_sets` | `None` | `{feature: [genes]}` mapping for raw-gene scoring. |
| `inner_groups` | `None` | Group labels for grouped inner CV. |
| `locked_gene_set_min_genes` | `5` | Minimum matched genes for raw-gene locked-set scoring. |
| `locked_gene_set_min_coverage` | `0.6` | Minimum matched fraction for raw-gene locked-set scoring. |

Returns a bundle dict; use `save_bundle(bundle, "vaxscope_model.pkl")` to write `.pkl` + `.json`.

#### `predict_bundle(bundle, frame)`

No tunable threshold parameters: uses the locked transform/selector/models, fixed probability threshold `0.5`, and stored locked-gene-set thresholds. Accepts pre-scored features or raw gene columns (when locked gene sets exist). Returns a DataFrame with per-subject predictions (and per-family columns if present).

#### `save_bundle(bundle, path)`, `load_bundle(path)`, `load_gene_sets_file(path)`

`save_bundle` writes pickle + JSON manifest; `load_gene_sets_file` reads `.json` (`{feature: [genes]}`) or `.csv` (`feature,genes`, genes `;`-separated).

### 8.3 Prep helpers (`vaxscope.prep`)

- `load_tx2gene(path)`: CSV/TSV mapping; recognizes `transcript/transcript_id/tx/tx_id/name` and `gene/gene_id/gene_name/symbol`, otherwise uses first two columns.
- `parse_salmon_quant(quant_dir, sample_ids=None, tx2gene=None, abundance="NumReads")`: reads `quant/<sample>/quant.sf`; `abundance` can be `NumReads` or `TPM`; optional `tx2gene` aggregation.
- `parse_featurecounts(path, sample_ids=None)`: parses `featureCounts.txt` (skips comment/annotation columns, keeps requested samples).
- `counts_to_table(counts, sheet, modules_df=None, baseline_visit="D0", followup_visit="D7", min_coverage=0.6, min_cpm=1.0, min_samples=1)`: returns `(modeling_table, coverage_qc)` after filtering, CPM normalization, rank/Δ-rank encoding and optional module scoring.
- `build_fastq_commands(sheet, out, quantifier, index, gtf, threads)`: builds the `fastp`/`salmon`/`STAR`/`featureCounts` shell-command list for a sample sheet; `quantifier` is `salmon` or `star`; `index`/`gtf` may be `None` (placeholders written in dry-run mode).

### 8.4 Biology helpers (`vaxscope.biology`)

- `score(before, after, modules, min_coverage=0.6)`: module scoring with within-sample ranks (or paired rank difference if `before` given); coverage threshold only.
- `enrich(modules, evidence)`: hypergeometric enrichment requiring `modality,contrast,gene,hit` including background (`hit=0` rows); global BH correction.

### 8.5 Benchmark helpers

- `core.run(d, out, axis="study", task="classification", learners="all", k=10, seed=42)`: nested clinical/RNA benchmark used by `vaxscope benchmark`/`demo`; `d` requires `clinical__*` plus at least one RNA family; `learners="all"` or comma-separated names; writes `benchmark.csv`, `by_group.csv`, `predictions.csv`, `choices.csv`, `module_selection.csv`, `module_frequency.csv`, `warnings.csv`, `run.json`.
- `fast.evaluate(d, out, axis="study", task="classification", k=10, seed=42, trees=True, anchor=None)`: dual-view `clinical`/`joint`/`blend` benchmark used by `vaxscope fast`; `trees=False` corresponds to `--linear-only`; `anchor` is a baseline column for regression only.
- `rna.evaluate(frame, axis="study", folds=5, repeats=1, k=10, seed=42)`: continuous RNA-only evaluation; `folds` (2–20) and `repeats` (1–20) only apply to `axis="within"`; returns `(predictions, metrics, selected_features)` DataFrames.

---

## 9. Worked command-line examples

### 9.1 Demo → fast benchmark → locked bundle → `n = 1` prediction

```bash
vaxscope demo --out results/demo
vaxscope fast results/demo/synthetic.csv --out results/fast_cls
vaxscope fit results/demo/synthetic.csv --task classification --mode all --out results/bundle
head -n 2 results/demo/synthetic.csv > results/one_subject.csv
vaxscope predict results/one_subject.csv --model results/bundle/vaxscope_model.pkl --out results/pred_n1
```

Verified seed-42 outputs:
- `demo` (`benchmark.csv`): `clinical` AUROC **0.4769** (Brier **0.2530**) vs `selected_RNA` AUROC **0.7465** (Brier **0.2121**).
- `fast` (`benchmark.csv`): `clinical` AUROC **0.4711** (Brier **0.2523**), `joint` AUROC **0.7384** (Brier **0.2198**), `blend` AUROC **0.7269** (Brier **0.2335**).
- `fit` + `predict` (`n = 1`, subject `demo-0-0`): `core = 0.3272`, `consensus = 0.1686`, `consensus_votes_high = 0/7`, `predicted_class = Low`.

### 9.2 Platform holdout and paired expression → direct/anchored regression

```bash
vaxscope benchmark results/demo/synthetic.csv --axis assay_platform --learners logit,lda --out results/platform

python examples/prepare.py results/demo/synthetic.csv --out results/input
vaxscope score --baseline results/input/d0.csv --followup results/input/d7.csv --modules results/input/modules.csv --out results/btm
python examples/join_scores.py results/input/participants.csv results/btm/scores.csv --out results/regression.csv

vaxscope fast results/regression.csv --task regression --out results/direct
vaxscope fast results/regression.csv --task regression --anchor clinical__baseline --out results/anchor
vaxscope fast results/regression.csv --task regression --anchor clinical__baseline --linear-only --out results/linear
```

Direct mode predicts the post-vaccination target directly (recommended for antigen-naive or ceiling-truncated assays). Optional `--anchor` predicts Δ = post − pre and adds baseline back at inference, appropriate when pre-vaccination titres are measured on the same scale.

### 9.3 RNA-only continuous prediction

```bash
python examples/rna_demo.py --out results/toy_rna
vaxscope rna results/toy_rna/training.csv --out results/toy_held_out
# or internal repeated CV:
vaxscope rna results/toy_rna/training.csv --axis within --folds 5 --repeats 5 --out results/toy_within
```

### 9.4 FASTQ plan, evidence and multi-omics

```bash
# Auditable FASTQ script without executing alignment
vaxscope prep --samples sample_sheet.csv --quantifier salmon --index /path/to/salmon_idx --dry-run --out results/fastq_plan

# Gene-set overlap with global BH FDR
vaxscope evidence --modules results/input/modules.csv --evidence results/input/evidence.csv --out results/evidence

# Multi-omics demo (requires optional extras; pyarrow may be needed for genome demo)
python -m pip install ".[omics]" "pyarrow>=19,<23"
python examples/omics_demo.py --out results/toy_omics --genome
vaxscope omics --paired results/toy_omics/pairs.csv --sets results/toy_omics/sets.csv \
  --analyses differential,enrichment,joint --plots volcano,dot,scatter,cluster --formats pdf,png --out results/molecular
vaxscope omics --analyses browser,profile,hic --track ATAC=results/toy_omics/ATAC.bw --track ChIP=results/toy_omics/ChIP.bw \
  --sites results/toy_omics/sites.csv --assembly mock --region chrDemo:0-40000 --hic results/toy_omics/demo.hic \
  --resolution 1000 --plots all --formats svg,pdf --out results/locus
```

---

## 10. Optional multi-omics analyses and plots

`vaxscope omics` is independent of model fitting and performs exploratory molecular analyses. See [docs/Omics.md](docs/Omics.md) for full input schemas and statistical assumptions.

- **Differential**: `--paired` (gene,layer,donor,before,after) with two-sided one-sample t-tests on paired differences; or `--effects` (gene,layer,effect,p) from an upstream model.
- **Enrichment**: `--sets` (module,gene), one-sided hypergeometric tests against the full tested universe per layer, with global BH correction.
- **Joint**: multi-layer gene concordance and descriptive ranking (Spearman correlation on complete intersection; no combined P-value).
- **Genome**: `--track LABEL=local.bw`, `--sites gene,chrom,tss,strand`, `--flank`, `--bins`, `--region`, `--assembly`; browser/profile panels.
- **Hi-C**: local `.hic`, `--resolution`, `--normalization NONE|<stored weights>`; heatmap shows ln(1+contact) while CSV retains the requested matrix.
- **Plots**: `volcano`, `dot`, `scatter`, `cluster`, `browser`, `profile`, `hic`; formats `pdf`, `png`, `svg`. The program does not perform alignment, peak calling, liftover or cross-study batch correction.

---

## 11. Companion study: validation and benchmark summary

The companion study evaluates VaxScope across 9 influenza microarray cohorts ($n = 246$, 4 platforms), 7 independent bulk RNA-seq cohorts (seasonal influenza, SARS-CoV-2 mRNA/adenoviral, Priorix MMR) and 6 pan-vaccine durability cohorts ($n = 145$, D100–D365). Key results:

| Validation setting | Cohort / vaccine scope | Task & protocol | VaxScope performance |
|---|---|---|---|
| **9-study influenza discovery** | 9 ImmPort TIV cohorts ($n = 246$, H1/H3/B) | 9-study LOSO RNA-only High/Low Brier | **0.2399** (0.259 s; lowest mean Brier; unique Pareto optimum in Brier–runtime comparison) |
| **9-study anchored titre regression** | 9 ImmPort TIV cohorts ($n = 246$, H1/H3/B) | 9-study LOSO MAE (`--anchor`, log₂ HAI) | **1.4615** (19/27 folds vs clinical, P=0.021; 23/27 vs unanchored, P=0.0011) |
| **Pan-vaccine durability** | 6 vaccines ($n = 145$: RTS,S, MPSV4, H5N1, BNT162b2, Flu CHI, Flu D7) | Leave-one-cohort-out (LOCO) AUROC | Unweighted mean **0.719** vs RandomForest 0.643 (weighted 0.647 vs 0.610; largest cohort Flu D7 0.467 vs 0.531) |
| **1-year MMR RNA-seq durability** | Priorix MMR whole-blood 3′ mRNA-seq ($n = 39$, D365) | Clinical+RNA compatibility regression (ρ) | Measles **0.75**, Mumps **0.73**, Rubella **0.85** |
| **Locked `n = 1` inference audit** | Held-out external donor projection (25 single-subject runs) | Zero-refit `predict_bundle` latency | **~44 ms/subject** pre-scored (median 44.3 ms); **4.14 s** raw-gene locked-set scoring |

### 11.1 Software benchmark (9-study LOSO, single-thread CPU)

| Track | Workflow | Mean loss (↓) | Median 9-fold wall time | Speedup of Core | Pareto status |
|---|---|---:|---:|---:|---|
| **RNA-only classification** | **VaxScope Core** | **0.2399** (Brier) | **0.26 s** | **1.0×** | **Unique Pareto optimum in Brier–runtime (dominates 10/10)** |
| RNA-only classification | glmnet (ENet/Logit) | 0.2417 | 2.76 s | 10.7× | Dominated by Core |
| RNA-only classification | AutoML-7 (SIMON; ≡ VaxScope_Best) | 0.2432 | 29.87 s | **115.4×** | Dominated by Core |
| RNA-only classification | XGBoost | 0.2468 | 9.43 s | 36.4× | Dominated by Core |
| RNA-only classification | MLP | 0.2474 | 71.60 s | **276.7×** | Dominated by Core |
| RNA-only classification | Prevalence baseline | 0.2481 | 0.001 s | — | Reference |
| RNA-only classification | GBM | 0.2486 | 28.11 s | 108.6× | Dominated by Core |
| RNA-only classification | LightGBM | 0.2496 | 4.95 s | 19.1× | Dominated by Core |
| RNA-only classification | PLS (mixOmics) | 0.2500 | 2.87 s | 11.1× | Dominated by Core |
| RNA-only classification | RandomForest | 0.2505 | 54.33 s | **209.9×** | Dominated by Core |
| RNA-only classification | SVM (RBF) | 0.2521 | 4.31 s | 16.6× | Dominated by Core |
| RNA-only classification | VaxScope Consensus | 0.2569 | 4.62 s | 17.9× | Dominated by Core |
| RNA-only classification | CART | 0.2724 | 1.16 s | 4.5× | Dominated by Core |
| **Anchored titre regression** | **VaxScope** | **1.4615** (MAE) | **0.45 s** | **1.0×** | **Pareto-optimal in MAE–runtime (dominates 9/10)** |
| Anchored titre regression | randomForest | 1.5325 | 17.74 s | **39.4×** | Dominated by VaxScope |
| Anchored titre regression | glmnet | 1.5375 | 0.22 s | 0.5× | Pareto frontier (higher MAE) |
| Anchored titre regression | AutoML-7 (SIMON-style) | 1.5503 | 57.67 s | **128.2×** | Dominated by VaxScope |

**Important interpretation caveats.** Paired fold-level ΔBrier vs `AutoML-7` was `+0.0010` (95% CI `[−0.0051, +0.0074]`, Wilcoxon `P = 0.92`), so the Brier advantage over the strongest AutoML/elastic-net comparators is modest rather than significant. `VaxScope Core` mean AUROC was 0.5825 (rank 8/12 ML methods), whereas `Consensus` reached AUROC 0.6093 at higher Brier (0.2569). `VaxScope_Best` and `AutoML-7 (SIMON)` share the same 7-family inner-CV search and are reported once. External workflows were run with nested inner-LOSO selection including preprocessing and `SelectKBest` refit inside every inner split (~57 fits/fold vs 2 for Core). Paired bootstrap CIs and Wilcoxon tests are supplied in the companion study's `server_rna_cls_software_paired_stats.csv`.

### 11.2 Biological summary and scope

- Multi-omics audits support a **two-axis** architecture: an early peak/plasmablast-mitotic axis (`M8`, `S3`, `M6`, `M15`) and a long-term platelet/ECM durability axis (`M2.0`, `M2.1`, `M63`, `M140`, `M85`).
- Across 28 shared modules the durability and D28-peak axes are near-orthogonal (Spearman ρ = −0.17, P = 0.391); this is limited by the 28-module shared summary panel and does not constitute a full ~340-BTM genome-wide test.
- The `S3` plasma-surface divergence between influenza/MMR and primary COVID-19 vaccination is associated with the observed cross-virus transfer cliff; it is a hypothesis-generating mechanism, not causal proof.
- Independent scRNA-seq (7,704 QC cells; ASC 0.36%→1.59%, OR=4.42, P=2.21×10⁻⁸), ATAC-seq (4 donors; 2,043 peaks; two-sided P=2.74×10⁻⁵ for M8/M6/M15/S3 openness) and bulk RNA analyses are decoupled from predictive model fitting.

---

## 12. Reproducibility, testing and environment

- **Reference environment used for this release**: Python 3.12.2, NumPy 1.26.4, pandas 2.2.2, SciPy 1.12.0, scikit-learn 1.6.1, threadpoolctl 3.x; companion benchmark scripts additionally used LightGBM 4.x and XGBoost 2.x.
- **Leakage controls**: outer-fold preprocessing/screening only; inner-CV preprocessing and `SelectKBest` are refit on each inner-training split; backward-elimination ablations are nested per outer training fold with matched random-5-module null draws; functional annotation applies global BH FDR over the full module × term grid.
- **Tests**:

```bash
python -m pip install -e .
python -m pytest -q tests/
```

Current status: `25 passed, 1 skipped` (the skipped test requires the optional `.[omics]` extras).

- **Code availability**: GitHub `https://github.com/yuleiliu2000-gif/VaxScope` (MIT license). An archived release DOI (Zenodo) is reserved at `10.5281/zenodo.XXXXXXX` and will be minted from the tagged v0.5.0 release.
- **Data availability**: worked examples use synthetic data only; public cohort accessions used in the companion manuscript are listed in the manuscript Reporting Summary.

---

## 13. Limitations and responsible use

- VaxScope is a **research evaluation framework**, not a medical device or individual clinical decision tool.
- Predictions concern **laboratory humoral immunogenicity** (antibody response class/titre/durability), not clinical efficacy against infection or disease.
- Many continuous RNA-only endpoints do not beat the training-fold mean baseline; performance is cohort- and endpoint-dependent, and label definitions materially affect AUROC.
- `n = 1` inference is fast on pre-scored features (~44 ms) but requires on-the-fly ranking/scoring (~4.1 s) for raw-gene input; probability shifts across assays (e.g. HAI → microneutralization) require assay-matched recalibration.
- Optional multi-omics analyses are exploratory and observational; scRNA-seq is limited to 7,704 QC cells (including only 65 ASCs with residual ambient monocyte RNA), ATAC-seq has 4 donors, and the shared durability module panel contains 28 modules.
- External-workflow benchmark scripts are study-specific and not bundled in the pip package; the bundled `benchmark` command compares the internal learner families.

---

## 14. Troubleshooting

- **Command not found**: activate the virtual environment or run `python -m vaxscope.cli --help`.
- **Output directory occupied**: always pass a fresh or empty `--out` directory.
- **Zero eligible modules / low coverage**: inspect gene identifier conventions and `coverage.csv` before joining modules; ensure identifiers match between counts and module tables.
- **Plotting or bigWig/Hi-C errors**: install `python -m pip install ".[omics]"`; for genome demo data also check `pyarrow`.
- **FASTQ execution fails**: run with `--dry-run` and inspect `run_fastq_pipeline.sh`; ensure `fastp` and either `salmon` or `STAR`/`featureCounts` are on `PATH`.
- **Locked raw-gene prediction needs gene sets**: pass `--gene-sets` at `fit` time or use a pre-scored feature table.

---

## 15. Citation and license

If you use VaxScope in published work, please cite the software metadata recorded in [CITATION.cff](CITATION.cff). VaxScope is released under the [MIT License](LICENSE).
