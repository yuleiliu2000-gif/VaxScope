# VaxScope

[中文使用指南](docs/README_zh.md) · [Methods](docs/Methods.md) · [Download ZIP](https://github.com/yuleiliu2000-gif/VaxScope/archive/refs/heads/main.zip) · [Citation](CITATION.cff) · [MIT license](LICENSE)

VaxScope is a Python command-line tool for evaluating antibody response predictions across independent studies. The RNA-only workflow predicts a continuous antibody titre from bulk expression or blood transcription modules (BTMs). It also provides paired molecular analysis and configurable figures.

**Version 0.4.0** requires Python 3.10 or newer. The examples below generate all inputs locally. No patient data, pretrained model, GPU or server account is needed. This software evaluates labeled research cohorts and does not provide individual clinical advice.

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

Expect `vaxscope 0.4.0`. Pip installs NumPy, pandas, SciPy, scikit-learn and threadpoolctl. See [pyproject.toml](pyproject.toml) for version ranges. If activation is unavailable, use the virtual environment’s Python directly, for example `.\.venv\Scripts\python.exe -m pip install .` and `.\.venv\Scripts\python.exe -m vaxscope.cli --help` on Windows.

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

## Predict antibody titres from bulk RNA alone

Prepare per-participant gene expression matrices with an `id` column. For a single visit, run `score` with `--followup` and `--modules`; for paired changes, also pass `--baseline`. Join scores to the measured outcome by participant ID. Use a unique ID per participant, one endpoint per file, and `study,endpoint,predict_day,outcome_day,target` columns. Transform antibody titres to the desired scale before fitting, such as log₂ HAI. Genes supplied directly must use a `gene__` prefix. Rank-based module columns use `module__`.

Run a complete example with synthetic expression and antibody titre data.

```bash
python examples/rna_demo.py --out toy_rna
vaxscope rna toy_rna/training.csv --out toy_held_out
```

With your own input files

```bash
vaxscope score --followup day7.csv --modules membership.csv --out day7_scores
vaxscope rna joined.csv --out held_studies
vaxscope rna single_cohort.csv --axis within --folds 5 --repeats 5 --out internal_cv
```

The `rna` command uses only prefixed RNA features. It estimates imputation, scaling and feature selection inside each training fold. It compares its fixed ridge–ExtraTrees average with a fold-mean predictor, ridge with all RNA features, ridge with selected features and a forest on the same selected features. Outputs include fold metrics, out-of-fold predictions and selected features. `benchmark.csv` also reports `ranking_auc`: the area under the ROC curve for separating titres above the median from titres below it, using the continuous prediction as the score. Ties at the median are omitted, and repeated predictions are averaged by participant. Chance ranking is 0.5. This is a ranking summary of the continuous model, not a separately trained classifier. `--axis within` estimates internal validation for one study. A study holdout tests transfer to another study. The optional `omics` command uses independent processed molecular data.

## Research context

Antibody titres are laboratory measures of immunogenicity. The RNA-only prediction workflow and the molecular interpretation commands can be used independently. The original clinical and joint comparisons remain available through `fast` and `benchmark` for separate research questions.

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
