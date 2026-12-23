# VaxScope

[中文使用指南](docs/README_zh.md) · [Methods](docs/Methods.md) · [Download ZIP](https://github.com/yuleiliu2000-gif/VaxScope/archive/refs/heads/main.zip) · [Citation](CITATION.cff) · [MIT license](LICENSE)

VaxScope is a Python command-line tool for evaluating antibody response predictions across independent studies. Compare a clinical baseline with a model that adds blood transcription modules (BTMs), inspect predictions for each held-out study, and check whether a module overlaps an independent set of genes.

**Version 0.3.0** requires Python 3.10 or newer. The examples below generate all inputs locally. No patient data, pretrained model, GPU or server account is needed. This software evaluates labeled research cohorts and does not provide individual clinical advice.

## Download and install

Use Python 3.10–3.12 for the documented setup. Clone the repository or extract the [source ZIP](https://github.com/yuleiliu2000-gif/VaxScope/archive/refs/heads/main.zip). With the ZIP, open a terminal in the extracted directory containing `pyproject.toml` and skip the first two lines.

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

Expect `vaxscope 0.3.0`. Pip installs NumPy, pandas, SciPy, scikit-learn and threadpoolctl. See [pyproject.toml](pyproject.toml) for version ranges. If activation is unavailable, use the virtual environment’s Python directly, for example `.\.venv\Scripts\python.exe -m pip install .` and `.\.venv\Scripts\python.exe -m vaxscope.cli --help` on Windows.

## First run

Run from the project root with the environment active. **Choose a new or empty directory for every `--out`**. The CLI protects previous results from being overwritten.

```bash
vaxscope demo --out results/demo
vaxscope fast results/demo/synthetic.csv --out results/classification
```

1. `demo` creates 144 synthetic participants across six studies and runs a nested classification benchmark with logistic regression and LDA.
2. `fast` holds out each study in turn using a fixed model. Open [the output guide](#reading-results) or view `results/classification/benchmark.csv`. The three rows compare clinical features alone, clinical plus selected modules, and their equal-weight average.

Example output from the synthetic run with seed 42, rounded to four decimals. Values may vary slightly by library version.

| Model | AUROC ↑ | Average precision ↑ | Brier ↓ |
|---|---:|---:|---:|
| clinical | 0.4711 | 0.5337 | 0.2523 |
| joint | 0.7384 | 0.7483 | 0.2198 |
| blend | 0.7269 | 0.7374 | 0.2335 |

These numbers check the installation only. The demo uses arbitrary module IDs and simulated signal. They have no biological interpretation.

## Worked examples

Run the following commands in order after the first run. Each command also accepts `--help`.

### 1. Hold out an assay platform

```bash
vaxscope benchmark results/demo/synthetic.csv --axis assay_platform --learners logit,lda --out results/platform
```

The example has two platforms. Each outer fold excludes **all studies** represented in its test platform. Within training, leave-one-study-out validation selects the learner with the lowest mean Brier score for classification or MAE for regression. Compare `clinical` and `selected_RNA` in `results/platform/benchmark.csv`. Inspect `choices.csv` for each fold’s selected model.

| Setting | Options |
|---|---|
| `--axis` | `study` (default), `assay_platform`, `vaccine_platform`, `virus` |
| `--task` | `classification` (default) or `regression` |
| `--k` / `--seed` | Up to 10 selected modules per training fold by default, seed 42 |
| `benchmark --learners` | `all` by default, or a comma-separated subset without spaces |
| Classification | `logit,lda,nb,rf,extra,boost,mlp` |
| Regression | `ridge,enet` |

### 2. From paired expression to a modeling table

[prepare.py](examples/prepare.py) generates two mock expression matrices, a module membership list, an evidence table and continuous outcomes. [join_scores.py](examples/join_scores.py) requires a one-to-one match of participant IDs and refuses to overwrite a file.

```bash
python examples/prepare.py results/demo/synthetic.csv --out results/input
vaxscope score --baseline results/input/d0.csv --followup results/input/d7.csv --modules results/input/modules.csv --out results/btm
python examples/join_scores.py results/input/participants.csv results/btm/scores.csv --out results/regression.csv
```

The two expression files have one row per `id` and one numeric column per gene. Supply matching ID and gene sets, finite expression values and no metadata columns besides `id`. The membership CSV uses one `module,gene` pair per row. Use a consistent gene identifier system across files. Supply your own membership table for research data.

For each participant, `score` ranks genes within each sample, subtracts baseline percentile ranks from follow-up ranks and averages the differences over observed module genes. Check `coverage.csv` before modeling. Modules below `--min-coverage 0.6` are omitted from `scores.csv`. The example retains six modules for all 144 participants.

### 3. Compare direct and baseline-anchored regression

```bash
vaxscope fast results/regression.csv --task regression --out results/direct
vaxscope fast results/regression.csv --task regression --anchor clinical__baseline --out results/anchor
vaxscope fast results/regression.csv --task regression --anchor clinical__baseline --linear-only --out results/linear
```

Direct mode predicts the target. Anchored regression predicts the difference from a known baseline and adds that baseline back to each held-out prediction. Use a finite baseline measured before the outcome, in the same units and transformation as the target. Never use the target itself or a post-outcome measurement as an anchor. Decide whether anchoring is appropriate before evaluating held-out data. `--linear-only` omits ExtraTrees in both views.

### 4. Test overlap with independent gene sets

```bash
vaxscope evidence --modules results/input/modules.csv --evidence results/input/evidence.csv --out results/evidence
```

Provide a CSV with `modality,contrast,gene,hit`. Each gene occurs once per modality and contrast. Include every tested gene, with hits marked 1 and background non-hits marked 0. Hit-only lists are rejected. The input is a precomputed gene table. Raw sequencing files require separate processing.

In `enrichment.csv`, mock module A has 3 overlaps among 4 measured members, with 5 hits in 24 tested genes. Its one-sided hypergeometric P value is about 0.0184 and its adjusted q value is about 0.1101. The Benjamini–Hochberg adjustment covers all valid tests in this run.

## Bring your own data

Start with the structure of `results/demo/synthetic.csv` for classification or `results/regression.csv` for regression. Use UTF-8 CSV, one row per participant and one endpoint per run. For multiple strains, prepare a separate table per strain. Keep real inputs and participant-level outputs private.

| Columns | Required content |
|---|---|
| `id`, `study` | Unique participant ID and independent study ID. Use consistent identifiers across cohorts. |
| Selected grouping column | Supply the matching column if you change `--axis` from `study`. |
| `assay`, `tissue`, `endpoint` | One fixed value per field within a run. |
| `predict_day`, `outcome_day` | One numeric value per field. Prediction must precede outcome. |
| `label_source`, `target` | Use `measured` for observed outcomes or `synthetic` for simulations. Use 0 and 1 for classification, finite numeric values for regression. |
| `clinical__*` | At least one numeric clinical feature available at prediction time, e.g. `clinical__age`. |
| `module__*` | At least one module score for `fast`. Use the output of `score` or your own prespecified scores. |
| Optional benchmark features | `benchmark` accepts `module__*`, `gene__*` or `cell__*` as RNA inputs. Supply at least one such family. Optional controls are one `ref__*` score or exactly 12 `panel__*` scores. |

Both evaluators validate splits. Use at least two groups on the selected axis. Every outer split must retain at least two independent training studies after exclusions. Under study holdout this requires at least three studies in total. Each inner training set needs at least four rows and varying outcomes, with at least two observations per class for classification. Fit all data-dependent preprocessing upstream with care. VaxScope fits its own imputation, scaling and feature selection on training data only.

## Reading results

| Output | What to inspect |
|---|---|
| `benchmark.csv` | Equal-weight mean of held-out group metrics. Lower Brier, MAE and RMSE are better. Higher AUROC and average precision are better. |
| `by_group.csv` | Per-group performance and sample count. In nested runs, positive `gain` means lower loss than the clinical model. Check single-class folds where AUROC is undefined. |
| `predictions.csv` | Out-of-fold predictions with IDs and targets. Fast output is wide. Nested output has one row per participant and model. |
| `run.json` | Version, task, split axis, seed and settings. Preserve this file with your environment and input versions. |
| `timing_and_modules.csv` | Per-fold timings and selected modules for `fast`. |
| `choices.csv`, `module_selection.csv`, `module_frequency.csv`, `warnings.csv` | Nested selections, module stability and fitting warnings for `benchmark` and `demo`. |

## Optional multi-omics analyses and plots

Version 0.3 adds `vaxscope omics`. Choose the analyses independently of the figures. Omitting `--plots` produces tables and a run manifest only. See the [file formats and statistics](docs/Omics.md) and [Chinese guide](docs/README_zh.md). The examples use **synthetic data** and write to new directories.

### Paired contrasts, enrichment and joint analysis

The base install handles numerical molecular tables. Install the extras below for plots and genome files. The genome **example generator** also uses PyArrow. Python 3.12 on Linux or macOS is recommended for these optional tools.

```bash
python -m pip install ".[omics]" "pyarrow>=19,<23"
python examples/omics_demo.py --out toy --genome
vaxscope omics --paired toy/pairs.csv --sets toy/sets.csv --analyses differential,enrichment,joint --plots volcano,dot,scatter,cluster --formats pdf,png --out molecular
```

To run a single task without images, use `vaxscope omics --paired toy/pairs.csv --analyses differential --out effects_only`. Alternatively, pass a previously prepared table with `--effects effects_only/effects.csv`. For a base-only example, omit `--genome` in the generator and omit `--plots` in the analysis.

### Browser tracks, accessibility profiles and Hi-C

```bash
vaxscope omics --analyses browser,profile,hic --track ATAC=toy/ATAC.bw --track ChIP=toy/ChIP.bw --sites toy/sites.csv --assembly mock --region chrDemo:0-40000 --hic toy/demo.hic --resolution 1000 --plots all --formats svg,pdf --out locus
```

Use `--analyses hic --plots hic` with just the assembly, region, Hi-C file, resolution and output for a contact map. For TSS plots alone, give `--analyses profile --plots profile`, a track, sites, assembly and output. Browser and Hi-C intervals are **zero-based and half-open**. Supply tracks on the same genome build. Read the source experiment's signal units before comparing tracks.

| Analysis | Selectable panels | Outputs |
|---|---|---|
| `differential` | `volcano` per layer | `effects.csv` with global BH q |
| `enrichment` | `dot` | `enrichment.csv` with tested background and genes |
| `joint` | `scatter` per pair, `cluster` | `joint.csv`, `correlations.csv`, `cluster.csv` |
| `browser` | `browser` | `browser.csv`, optional `markers.csv` |
| `profile` | `profile` | strand-oriented `profiles.csv` and `profile_mean.csv` |
| `hic` | `hic` | `contacts.csv` with genomic bin starts |

The joint table ranks gene-level evidence across experiments. Concordance alone cannot establish regulation, replication or clinical utility. The optional genomic panels are descriptive. Raw contact counts depend strongly on genomic distance.

## Research context

![VaxScope analysis design and study results](docs/VaxScope.svg)

The diagram summarizes the manuscript analysis. The influenza study used 246 participants across nine studies and three strain-specific endpoints. The project’s reported mean MAE was 1.4615 log₂ HAI for anchored regression and its mean Brier score was 0.2129 for classification. Runtime depends on hardware, data and settings. The synthetic examples exercise the software independently of these estimates.

<details>
<summary>Selected manuscript comparisons across nine influenza studies</summary>

| Workflow | Regression Mean MAE (log₂ HAI) | Reg. 9-Fold Wall Time | Classification Mean Brier | Cls. Mean AUROC | Cls. 9-Fold Wall Time |
|---|---:|---:|---:|---:|---:|
| **VaxScope 0.2.0** | **1.4615** | **0.45 s** | **0.2129** | **0.7645** | **0.53 s** |
| `randomForest` | 1.5325 | 17.74 s | 0.2211 | 0.6768 | 6.89 s |
| `glmnet` | 1.5375 | 0.22 s | 0.2202 | 0.7217 | 0.30 s |
| `AutoML-7 (SIMON-style)` | 1.5503 | 57.67 s | 0.2200 | 0.7120 | 30.31 s |
| `gbm` | 1.5714 | 5.48 s | 0.2151 | 0.7135 | 5.98 s |
| `LightGBM` | 1.5765 | 4.60 s | 0.2165 | 0.7101 | 5.06 s |
| `XGBoost` | 1.5812 | 20.24 s | 0.2231 | 0.7187 | 11.42 s |
| `PLS (scikit-learn)` | 1.7999 | 0.94 s | 0.2555 | — | 1.76 s |

The AutoML-7 row represents a SIMON-style comparison. The R and external ML tools in this table are separate analyses.

</details>

The repository provides the evaluation CLI. Participant records, the study-specific BTM collection, external comparator pipelines and manuscript analysis tables are outside this distribution. The CLI expects a common endpoint and outcome day within each run. It does not automatically harmonize different follow-up windows.

## Troubleshooting and development

- **Command missing** — activate the environment used for installation or run `python -m vaxscope.cli --help`.
- **Output directory occupied** — choose a fresh output path. Use the new path in downstream commands too.
- **Split or label error** — check unique IDs, invariant metadata and study-by-group counts. Verify that both classes remain represented in training folds.
- **No module columns** — inspect gene naming and `coverage.csv` before joining.

For development, install with `python -m pip install -e .` and run the tests from the repository root.

```bash
python -m unittest discover -s tests -v
```

Please cite the software version recorded in [CITATION.cff](CITATION.cff). Source code is available under the [MIT license](LICENSE).
