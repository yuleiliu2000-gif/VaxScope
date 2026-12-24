# VaxScope v0.4.0 — Methods & Architecture Summary

VaxScope is a leakage-guarded computational framework for cross-cohort vaccine antibody prediction, long-term durability modeling, and exploratory multi-omics analysis.

## 1. Within-Sample BTM Rank-Delta Encoding (`vaxscope score`)
For each participant $i$ and time point $t \in \{\text{D0}, \text{D7}\}$, finitely measured genes $g \in \{1, \dots, G\}$ are transformed strictly within sample into fractional percentile ranks $r_{i,g}^{(t)} \in (0, 1]$, yielding paired transcriptional changes $\Delta r_{i,g} = r_{i,g}^{(\text{D7})} - r_{i,g}^{(\text{D0})}$. Each Blood Transcription Module (BTM) passing $\ge 60\%$ gene coverage is scored as the mean $\Delta r_{i,g}$ across measured member genes. Within-sample ranks are invariant to strictly increasing transformations of all genes in that sample. Gene-specific platform effects can remain.

## 2. Grouped Leakage Guard (`study`, `assay_platform`, `vaccine_platform`, `virus`)
Grouped evaluations enforce participant- and study-level isolation. RNA within-study cross-validation holds out participants in one study. When holding out any domain (study, assay platform, vaccine route, or virus), every study overlapping the held-out domain is automatically purged from training. Median imputation, $z$-score standardization, and univariate $F$-statistic Top-$k$ module selection ($k = 10$) are fit strictly inside each outer training fold.

## 3. Decoupled Dual-View Engine & Baseline Anchoring (`vaxscope fast`)
With fixed model settings, `vaxscope fast` fits two decoupled views inside each training fold:
- **Clinical view**: baseline clinical covariates ($X_{\text{clin}}$).
- **Joint view**: clinical covariates plus training-selected top-10 BTM rank-deltas ($[X_{\text{clin}}, X_{\text{BTM,top10}}]$).

Each view averages a strongly regularized linear estimator (`Ridge(alpha=50.0)` for regression; `LogisticRegression(C=0.02, max_iter=2000)` for classification) and 32 randomized trees (`ExtraTrees`, `min_samples_leaf=5`, `n_jobs=1`), followed by equal-weight view blending ($\hat{y} = 0.5\,\hat{y}_{\text{clin}} + 0.5\,\hat{y}_{\text{joint}}$). For continuous pre-existing immunity regression (e.g., seasonal influenza HAI), passing `--anchor <col>` models fold-change residuals $\Delta = y_{\text{post}} - y_{\text{pre}}$ and reconstructs $\hat{y}_{\text{post}} = y_{\text{pre}} + \hat{\Delta}$ at inference. For antigen-naive or floor/ceiling-truncated assays (e.g., primary SARS-CoV-2 mRNA or ceiling-truncated MMR IgG), omit `--anchor` (Direct mode).

## 4. Nested comparison (`vaxscope benchmark`)

For each outer fold, the training studies form an inner leave-one-study-out loop. VaxScope scores each learner and feature block using mean inner Brier loss or MAE. It refits each candidate on the outer training set. The `selected_RNA` row reports the predictions of the best inner RNA-containing candidate in each outer fold. The nested procedure uses seven classifier families or two regression families. Each candidate includes clinical variables.

## 5. Independent gene sets (`vaxscope evidence`)

For each modality and contrast, the universe consists of the unique tested genes supplied in the evidence table. Module members are intersected with this universe before a one-sided hypergeometric test for enrichment. Modules with no tested genes receive missing P and q values. One Benjamini–Hochberg adjustment covers all finite P values across modules, contrasts and modalities in a run. Enrichment indicates overlap and does not establish a causal mechanism.

## 6. Scope of the study analyses

The manuscript also investigates long-term outcomes across six vaccine cohorts and in a separate one-year MMR cohort. Its cohort harmonization, repeated cross-validation, permutation analyses and external software comparisons require study-specific processing outside the CLI. Use a single consistent endpoint, prediction day and outcome day per CLI run.

## 7. Optional molecular analysis

See [Omics](Omics.md) for paired contrasts, BH adjustment, directional enrichment, gene ranking, clustering, bigWig profiles, genome tracks and local .hic matrices. These analyses are separate from predictive model fitting.

## 8. RNA-only regression

`vaxscope rna` models a continuous target using only gene or module features. Each training fold defines imputation, constant-column removal, scaling and univariate ranking. The fixed predictor averages ridge regression and ExtraTrees. The same out-of-fold continuous predictions are also summarized by a ranking AUC: participants above the median titre are the positive class, participants below it are the negative class, and the predicted titre is the score. See the README for inputs and comparison models.
