# VaxScope

[![Version](https://img.shields.io/badge/version-0.5.0-007b71.svg)](pyproject.toml)
[![Python](https://img.shields.io/badge/python-3.10--3.12-32699c.svg)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/license-MIT-5f7382.svg)](LICENSE)

[中文使用指南](docs/README_zh.md) · [Methods](docs/Methods.md) · [Multi-Omics Guide](docs/Omics.md) · [Download ZIP](https://github.com/yuleiliu2000-gif/VaxScope/archive/refs/heads/main.zip) · [Citation](CITATION.cff) · [MIT License](LICENSE)

**VaxScope** is an open-source Python framework for cross-cohort vaccine antibody prediction, immune-durability modeling, single-subject (`n = 1`) projection, and independent multi-omics interpretation. Designed as an RNA-only primary workflow with optional baseline-titre anchoring (`--anchor`) and clinical covariates (`clinical__*`), VaxScope standardizes end-to-end systems vaccinology from raw FASTQ/count tables through leakage-guarded held-out evaluation and portable model deployment.

**Version 0.5.0** requires Python 3.10 or newer. All worked examples below generate synthetic inputs locally — no patient data, pretrained clinical weights, GPU, or server account is required. VaxScope is a research evaluation framework and does not provide individual clinical advice.

<p align="center">
  <img src="docs/images/flowchart.png" alt="VaxScope v0.5.0 workflow flowchart" width="96%">
</p>

---

## Key capabilities in v0.5.0

- **End-to-end ingestion (`vaxscope prep`)**: Runs `fastp` + `Salmon` or `STAR`/`featureCounts` (paired-end `-p --countReadPairs` enabled), parses the resulting `quant.sf` (optionally aggregated through `--tx2gene`) or `featureCounts.txt` files, filters low-expression genes (`<1 CPM`), and produces CPM-normalized, within-sample rank-encoded modeling tables. Precomputed count/TPM matrices are supported via `--counts`, and `--dry-run` still exports an auditable shell plan.
- **Three-tier immunological module engineering (`vaxscope.modules`)**: Combines **Tier 1** prior Blood Transcription Modules (`module__*`), **Tier 2** fold-locked single-sample unsupervised clusters (`sclust__SC*`), and **Tier 3** fold-locked multi-sample co-expression modules (`mclust__MC*`). Clustering uses complete linkage with an explicit per-module size cap (`max_cluster_size=150`) and low-expression/low-rank gene filtering; annotation applies global Benjamini–Hochberg FDR correction across the **full** module × term test grid (`annotate_modules`).
- **Multi-task & multi-engine modeling (`vaxscope.engine`, `fit`, `predict`, `rna`, `fast`, `benchmark`)**:
  - **Track 1 — `VaxScope Core`**: Sub-second 50/50 ensemble of L2-regularized linear (`LogisticRegression`/`Ridge`) and 32 randomized trees (`ExtraTrees`), achieving the unique Pareto optimum across 10 published ML/AutoML tools.
  - **Track 2 — 7-Family Engine (`best` & `consensus`)**: Nested inner-CV model selection (`best`) and 7-family probability/median aggregation with majority voting (`consensus`) across linear, discriminant, Bayes, tree, boosting, and neural families.
  - **Track 3 — Multi-horizon & `n = 1` deployment**: Supports 3-tier High/Low responder classification (High $\ge 4\times$, Low $< 2\times$, excluding $2\text{–}4\times$ intermediates), continuous peak-titre regression (direct RNA-only or optional `--anchor`), long-term durability modeling, and zero-refit single-subject (`n = 1`) inference from locked `.pkl` bundles (`~44 ms/subject` on pre-scored features; raw-gene locked-set scoring ranks ~15k genes on the fly in ~4.1 s).
- **Strict leakage guards**: Enforces study-, assay-platform-, vaccine-platform-, and virus-level grouped holdout (`--axis`), fitting imputation, scaling, unsupervised clustering, and Top-$k$ $F$-statistic selection strictly inside training folds—including refitting preprocessing and `SelectKBest` inside every inner-CV split for `best` model selection. Backward-elimination ablations are nested strictly inside outer training folds with matched random-5-module null controls.
- **Locked `n = 1` bundles with raw-gene scoring**: `fit_bundle` can persist `best_name` and locked gene sets; `predict_bundle` accepts either pre-scored feature tables or raw gene expression, ranking genes within each sample and scoring the locked gene sets on the fly.
- **Independent multi-omics audit (`vaxscope omics`, `evidence`)**: Separate exploratory workflows for paired differential contrasts, directional gene-set enrichment, multi-layer gene concordance, bigWig browser tracks, strand-oriented TSS accessibility profiles, and `.hic` contact matrices without retraining predictive models.

---

## Installation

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

Expect `vaxscope 0.5.0`. Core dependencies are NumPy, pandas, SciPy, scikit-learn, and threadpoolctl (see [pyproject.toml](pyproject.toml)). For plotting, bigWig tracks, and `.hic` contact matrices, install the optional multi-omics extras:

```bash
python -m pip install ".[omics]"
```

---

## Quickstart: end-to-end v0.5.0 synthetic demo

Run the unified v0.5.0 synthetic walkthrough (count-matrix `prep` + FASTQ dry-run plan $\rightarrow$ 3-tier modules & BH-FDR annotation $\rightarrow$ 6-study LOSO classification & direct/anchored regression across `core`/`best`/`consensus` $\rightarrow$ locked `n = 1` subject prediction):

```bash
python examples/unified_v05_demo.py --out results/v05_demo \
  --plot results/v05_demo/summary.png \
  --samples-plot results/v05_demo/samples.png
```

Omit `--plot` / `--samples-plot` on base-only installations without Matplotlib. Actual output from running `examples/unified_v05_demo.py` (seed 42, synthetic 6-study paired D0/D7 count cohort, $n = 144$ participants $\times$ 160 genes):

```text
1. Prep: 144 participants x 160 genes; Tier-1 BTM pass: 10/10; FASTQ dry-run cmds (3 subjects): 12
2. 3-Tier Labels (>=4x High / <2x Low): High=53, Low=54, Excluded 2-4x=37 (evaluable=True)
3. Top Tier-3 Module Annotation: MC2 -> GO:Type_I_Interferon_Signaling (overlap=12/12, BH q=1.158e-14)
6. Locked Single-Subject (n=1) Inference (S6_P01, true=High):
   Core P(High)=0.6529 | Consensus P(High)=0.7982 | Votes=7/7 | Class=High | Latency=17.3 ms
```

| Task & Mode | Model | AUROC ↑ | Brier ↓ | MAE ↓ (log₂ HAI) | Spearman $\rho$ ↑ |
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

> **Note**: Synthetic demo metrics verify the installation and pipeline integrity only and carry no biological interpretation.

---

## CLI subcommands & user-selectable options

Every command requires a fresh or empty `--out` directory to protect existing outputs, and every subcommand supports `--help`.

| Subcommand | Purpose | Key user-selectable options |
|---|---|---|
| `vaxscope prep` | FASTQ (`fastp` + `salmon`/`STAR`) or gene-by-sample count matrix $\rightarrow$ parsed `quant.sf`/`featureCounts.txt` $\rightarrow$ CPM-normalized, rank-encoded modeling table | `--samples`, `--counts`, `--quantifier {salmon,star}`, `--tx2gene`, `--index`, `--gtf`, `--modules`, `--baseline-visit D0`, `--followup-visit D7`, `--min-cpm 1.0`, `--min-samples 1`, `--min-coverage 0.6`, `--threads 4`, `--dry-run` |
| `vaxscope score` | Within-sample percentile-rank or paired $\Delta$-rank BTM module scoring | `--followup`, `--baseline` (optional), `--modules`, `--min-coverage 0.6` |
| `vaxscope fit` | Fit and save a locked portable `.pkl` + `.json` bundle (automatically consumes `module__*`, `sclust__*`, `mclust__*`, `gene__*`; optional locked gene sets enable raw-gene `n = 1` scoring) | `--task {classification,regression}`, `--mode {core,best,consensus,all}`, `--gene-sets <json/csv>`, `--k 10`, `--seed 42`, `--anchor <col>` (optional), `--use-clinical` (optional `clinical__*`) |
| `vaxscope predict` | Zero-refit cohort or single-subject (`n = 1`) prediction from a locked bundle | `--model <vaxscope_model.pkl>`, `--out` |
| `vaxscope rna` | RNA-only continuous titre prediction (grouped holdout or within-study repeated CV) | `--axis {study,assay_platform,vaccine_platform,virus,within}`, `--folds 5`, `--repeats 1`, `--k 10`, `--seed 42` |
| `vaxscope fast` | Decoupled dual-view clinical + RNA benchmark (compat mode) | `--task {classification,regression}`, `--axis`, `--anchor <col>`, `--linear-only`, `--k 10`, `--seed 42` |
| `vaxscope benchmark` | Nested inner-LOSO comparison across learner families and feature blocks | `--task {classification,regression}`, `--axis`, `--learners all\|logit,lda,nb,rf,extra,boost,mlp\|ridge,enet`, `--k 10`, `--seed 42` |
| `vaxscope demo` | Generate synthetic 6-study dataset ($n = 144$) and run nested validation | `--axis`, `--learners`, `--k 10`, `--seed 42` |
| `vaxscope evidence` | Hypergeometric gene-set overlap with global BH FDR correction | `--modules`, `--evidence` |
| `vaxscope omics` | Independent multi-omics differential, enrichment, joint, browser, TSS profile, and Hi-C analyses & plots | `--paired`, `--effects`, `--sets`, `--analyses`, `--plots`, `--formats`, `--track`, `--sites`, `--assembly`, `--region`, `--hic`, `--resolution`, `--normalization` |

### Python API for 3-tier modules, 3-tier labels & engine dispatch

```python
from vaxscope.modules import (
    fit_single_sample_modules,   # Tier 2: fold-locked single-sample clusters (sclust__SC*)
    fit_multi_sample_modules,    # Tier 3: fold-locked multi-sample clusters (mclust__MC*)
    score_gene_sets,             # Score Tier 1/2/3 modules on rank or delta-rank matrices
    load_gmt, annotate_modules,  # Automated GO/Reactome/BTM hypergeometric BH-FDR annotation
)
from vaxscope.engine import (
    make_response_labels,        # 3-tier High (>=4x) / Low (<2x) labeling, excluding 2-4x
    fit_predict_engines,         # Fold-level Core, Best (7-family), and Consensus dispatch
    fit_bundle, predict_bundle,  # Portable locked bundles & n=1 zero-refit projection
)
```

---

## Tested CLI worked examples

### 1. From synthetic cohort to locked `n = 1` inference (`demo` $\rightarrow$ `fast` $\rightarrow$ `fit` $\rightarrow$ `predict`)

```bash
vaxscope demo --out results/demo
vaxscope fast results/demo/synthetic.csv --out results/fast_cls
vaxscope fit results/demo/synthetic.csv --task classification --mode all --out results/bundle
head -n 2 results/demo/synthetic.csv > results/one_subject.csv
vaxscope predict results/one_subject.csv --model results/bundle/vaxscope_model.pkl --out results/pred_n1
```

Verified outputs (seed 42):
- `demo` (`benchmark.csv`): `clinical` AUROC **0.4769** (Brier **0.2530**) vs `selected_RNA` AUROC **0.7465** (Brier **0.2121**).
- `fast` (`benchmark.csv`): `clinical` AUROC **0.4711** (Brier **0.2523**), `joint` AUROC **0.7384** (Brier **0.2198**), `blend` AUROC **0.7269** (Brier **0.2335**).
- `fit` + `predict` (`n = 1` subject `demo-0-0`): `core = 0.3272`, `consensus = 0.1686`, `consensus_votes_high = 0/7`, `predicted_class = Low`.

### 2. Platform holdout & paired expression to anchored regression

```bash
vaxscope benchmark results/demo/synthetic.csv --axis assay_platform --learners logit,lda --out results/platform

python examples/prepare.py results/demo/synthetic.csv --out results/input
vaxscope score --baseline results/input/d0.csv --followup results/input/d7.csv --modules results/input/modules.csv --out results/btm
python examples/join_scores.py results/input/participants.csv results/btm/scores.csv --out results/regression.csv

vaxscope fast results/regression.csv --task regression --out results/direct
vaxscope fast results/regression.csv --task regression --anchor clinical__baseline --out results/anchor
vaxscope fast results/regression.csv --task regression --anchor clinical__baseline --linear-only --out results/linear
```

Direct mode predicts the post-vaccination target directly (recommended for antigen-naive or ceiling-truncated assays). Optional `--anchor <col>` models fold-change residuals $\Delta = y_{\text{post}} - y_{\text{pre}}$ and adds the pre-vaccination baseline back at inference (appropriate when finite pre-vaccination titres are measured on the same scale).

### 3. RNA-only continuous titre prediction (`vaxscope rna`)

```bash
python examples/rna_demo.py --out results/toy_rna
vaxscope rna results/toy_rna/training.csv --out results/toy_held_out
```

Use `--axis within --folds 5 --repeats 5` for internal single-cohort cross-validation, or `--axis study` (default) for cross-study transfer. `benchmark.csv` reports `mae`, `rmse`, and `ranking_auc` (median-split ROC AUC computed from continuous out-of-fold predictions).

### 4. FASTQ dry-run & gene-set / multi-omics audit (`prep`, `evidence`, `omics`)

```bash
# Generate a reproducible fastp + salmon FASTQ processing script without executing alignment
vaxscope prep --samples sample_sheet.csv --quantifier salmon --index /path/to/salmon_idx --dry-run --out results/fastq_plan

# Independent gene-set overlap with global BH FDR
vaxscope evidence --modules results/input/modules.csv --evidence results/input/evidence.csv --out results/evidence

# Multi-omics differential, enrichment, joint concordance, browser tracks, TSS profiles & Hi-C
python -m pip install ".[omics]" "pyarrow>=19,<23"
python examples/omics_demo.py --out results/toy_omics --genome
vaxscope omics --paired results/toy_omics/pairs.csv --sets results/toy_omics/sets.csv \
  --analyses differential,enrichment,joint --plots volcano,dot,scatter,cluster --formats pdf,png --out results/molecular
vaxscope omics --analyses browser,profile,hic --track ATAC=results/toy_omics/ATAC.bw --track ChIP=results/toy_omics/ChIP.bw \
  --sites results/toy_omics/sites.csv --assembly mock --region chrDemo:0-40000 --hic results/toy_omics/demo.hic \
  --resolution 1000 --plots all --formats svg,pdf --out results/locus
```

---

## Companion study: external validation & biological summary

Across 9 influenza microarray cohorts ($n = 246$, 4 platforms), 7 independent bulk RNA-seq cohorts spanning seasonal influenza, SARS-CoV-2 mRNA/adenoviral, and Priorix MMR vaccines, and 6 pan-vaccine durability cohorts ($n = 145$, D100–D365), VaxScope demonstrates consistent cross-study generalization and uncovers an orthogonal **dual-axis** architecture separating early peak titres (Day-7 plasmablast / mitotic modules `M8`, `S3`, `M6`, `M15`) from long-term antibody durability (platelet / ECM / cytoskeletal modules `M2.0`, `M2.1`, `M63`, `M140`, `M85`).

| Validation Setting | Cohort / Vaccine Scope | Task & Protocol | VaxScope Performance |
|---|---|---|---|
| **9-Study Influenza Discovery** | 9 ImmPort TIV cohorts ($n = 246$, H1/H3/B) | 9-study LOSO RNA-only High/Low Brier | **0.2399** (unique Pareto optimum; 0.26 s) |
| **9-Study Anchored Titre Regression** | 9 ImmPort TIV cohorts ($n = 246$, H1/H3/B) | 9-study LOSO MAE (`--anchor`, log₂ HAI) | **1.4615** (19/27 folds vs clinical, $P = 0.021$; 23/27 vs unanchored, $P = 0.0011$) |
| **Pan-Vaccine Durability** | 6 vaccines ($n = 145$: RTS,S, MPSV4, H5N1, BNT162b2, Flu CHI, Flu D7) | Leave-one-cohort-out (LOCO) AUROC | **Mean 0.719** vs RandomForest 0.643 (RTS,S **0.971**, MPSV4 **0.833**, H5N1 **0.824**) |
| **1-Year MMR RNA-seq Durability** | Priorix MMR whole-blood 3′mRNA-seq ($n = 39$, D365) | Held-out D365 IgG regression ($\rho$) | Measles **$\rho = 0.75$**, Mumps **$\rho = 0.73$**, Rubella **$\rho = 0.85$** |
| **Locked `n = 1` Inference Audit** | Held-out TIV/LAIV & cohort projection ($n = 25$ single-subject runs) | Zero-refit `predict_bundle` latency | **~44 ms/subject** pre-scored (median 44.3 ms); **4.14 s** raw-gene locked-set scoring |

---

## Software benchmark vs 10 published ML & vaccinology tools

Audited on identical 9-study leave-one-study-out splits (single-threaded CPU median 9-fold wall time):

| Benchmark Track | Workflow | Mean Loss (↓) | Median 9-Fold Wall Time | Speedup of VaxScope Core | Pareto Status |
|---|---|---:|---:|---:|---|
| **RNA-only High/Low Cls (rerun)** | **VaxScope Core** | **0.2399** (Brier) | **0.26 s** | **1.0×** | **Unique Pareto optimum (dominates 10/10)** |
| RNA-only High/Low Cls (rerun) | glmnet (ENet/Logit) | 0.2417 | 2.76 s | 10.7× | Dominated by Core |
| RNA-only High/Low Cls (rerun) | AutoML-7 (SIMON; ≡ VaxScope_Best) | 0.2432 | 29.87 s | **115.4×** | Dominated by Core |
| RNA-only High/Low Cls (rerun) | XGBoost | 0.2468 | 9.43 s | 36.4× | Dominated by Core |
| RNA-only High/Low Cls (rerun) | MLP | 0.2474 | 71.60 s | **276.7×** | Dominated by Core |
| RNA-only High/Low Cls (rerun) | Prevalence baseline | 0.2481 | 0.001 s | — | Reference |
| RNA-only High/Low Cls (rerun) | GBM | 0.2486 | 28.11 s | 108.6× | Dominated by Core |
| RNA-only High/Low Cls (rerun) | LightGBM | 0.2496 | 4.95 s | 19.1× | Dominated by Core |
| RNA-only High/Low Cls (rerun) | PLS (mixOmics) | 0.2500 | 2.87 s | 11.1× | Dominated by Core |
| RNA-only High/Low Cls (rerun) | RandomForest | 0.2505 | 54.33 s | **209.9×** | Dominated by Core |
| RNA-only High/Low Cls (rerun) | SVM (RBF) | 0.2521 | 4.31 s | 16.6× | Dominated by Core |
| RNA-only High/Low Cls (rerun) | VaxScope Consensus | 0.2569 | 4.62 s | 17.9× | Dominated by Core |
| RNA-only High/Low Cls (rerun) | CART | 0.2724 | 1.16 s | 4.5× | Dominated by Core |
| **Anchored Titre Reg (`--anchor`)** | **VaxScope** | **1.4615** (MAE) | **0.45 s** | **1.0×** | **Pareto-optimal (dominates 9/10)** |
| Anchored Titre Reg (`--anchor`) | randomForest | 1.5325 | 17.74 s | **39.4×** | Dominated by VaxScope |
| Anchored Titre Reg (`--anchor`) | glmnet | 1.5375 | 0.22 s | 0.5× | Pareto frontier (higher MAE) |
| Anchored Titre Reg (`--anchor`) | AutoML-7 (SIMON-style) | 1.5503 | 57.67 s | **128.2×** | Dominated by VaxScope |

Paired fold-level ΔBrier vs `AutoML-7` was `+0.0010` (95% CI `[−0.0051, +0.0074]`, Wilcoxon `P = 0.92`), so the Brier advantage over the strongest AutoML/elastic-net comparators is modest rather than significant; `VaxScope Core` mean AUROC was 0.5825 (rank 8/12 ML methods), whereas `Consensus` reached AUROC 0.6093 at higher Brier (0.2569). `VaxScope_Best` and `AutoML-7 (SIMON)` share the same 7-family inner-CV search and are reported once. Paired bootstrap CIs and Wilcoxon tests are supplied in the companion study's `server_rna_cls_software_paired_stats.csv`.

---

## Bring your own data

Prepare a UTF-8 CSV with one row per participant and one endpoint per run (for multiple strains, run one table per strain). Keep participant-level inputs and out-of-fold predictions private.

| Columns | Requirement |
|---|---|
| `id`, `study` | Globally unique participant ID and independent cohort/study ID. |
| Grouping column | Include `assay_platform`, `vaccine_platform`, or `virus` when changing `--axis` from `study`. |
| `assay`, `tissue`, `endpoint` | Single constant value per run (required for `fast`/`benchmark`; `endpoint` required for `rna`). |
| `predict_day`, `outcome_day` | Constant numeric values per run; prediction must precede outcome (`predict_day < outcome_day`). |
| `label_source`, `target` | `measured` or `synthetic`; binary `{0, 1}` for classification or finite continuous values (e.g., log₂ HAI) for regression. |
| RNA features | At least one family prefixed with `module__*`, `sclust__*`, `mclust__*`, or `gene__*` (plus `cell__*` in `benchmark`). |
| Optional clinical / anchor | `clinical__*` columns are optional in `fit`/`predict` (enable via `--use-clinical`) and `--anchor <col>` enables residual baseline anchoring for regression. |

### Reading outputs

| File | Description |
|---|---|
| `benchmark.csv` | Equal-weight mean across held-out groups (lower Brier/MAE/RMSE and higher AUROC/AUPRC/`ranking_auc` are better). |
| `by_group.csv` / `by_fold.csv` | Per-group / per-fold metrics and sample counts (`gain > 0` indicates lower loss than clinical-only). |
| `predictions.csv` | Out-of-fold cohort predictions or locked `n = 1` predictions (`core`, 7-family members, `consensus`, `consensus_votes_high`, `predicted_class`). |
| `vaxscope_model.pkl` + `.json` | Portable locked bundle and human-readable manifest from `vaxscope fit`. |
| `run.json` | Software version, split axis, seed, and exact CLI settings for reproducibility. |

---

## Development, testing & troubleshooting

- **Command not found**: Activate your virtual environment or run `python -m vaxscope.cli --help`.
- **Output directory occupied**: Always pass a fresh or empty `--out` directory.
- **Zero eligible modules**: Inspect gene identifier conventions and `coverage.csv` before joining.

To run the full test suite from the repository root:

```bash
python -m pip install -e .
python -m pytest -q tests/
```

Current test status: `25 passed, 1 skipped` (the skipped test is the optional
multi-omics browser/contact-matrix test that requires `.[omics]` extras).

### Reproducibility notes

- **Reference environment used for this release**: Python 3.12.2, NumPy 1.26.4,
pandas 2.2.2, SciPy 1.12.0, scikit-learn 1.6.1, threadpoolctl 3.x;
optional benchmark extras: LightGBM 4.x, XGBoost 2.x.
- **Leakage controls**: outer-fold preprocessing/screening only; inner-CV
preprocessing and `SelectKBest` are refit on each inner-training split;
backward-elimination ablations are nested per outer training fold with matched
random-5-module null draws; functional annotation applies global BH FDR over the
full module × term grid.
- **Code availability**: GitHub `https://github.com/yuleiliu2000-gif/VaxScope`
(MIT license). An archived release DOI (Zenodo) is reserved at
`10.5281/zenodo.XXXXXXX` and will be minted from the tagged v0.5.0 release.
- **Data availability**: the worked examples in this repository use synthetic
data only; public cohort accessions used in the companion manuscript are listed
in the manuscript Reporting Summary.

## Citation & license

If you use VaxScope in published work, please cite the software metadata recorded in [CITATION.cff](CITATION.cff). VaxScope is released under the [MIT License](LICENSE).
