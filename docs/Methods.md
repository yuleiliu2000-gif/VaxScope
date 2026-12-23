# VaxScope v0.2.0 — Methods & Architecture Summary

VaxScope is a leakage-guarded computational framework for cross-cohort vaccine antibody prediction, long-term durability modeling, and orthogonal multi-omics validation.

## 1. Within-Sample BTM Rank-Delta Encoding (`vaxscope score`)
For each participant $i$ and time point $t \in \{\text{D0}, \text{D7}\}$, finitely measured genes $g \in \{1, \dots, G\}$ are transformed strictly within sample into fractional percentile ranks $r_{i,g}^{(t)} \in (0, 1]$, yielding paired transcriptional changes $\Delta r_{i,g} = r_{i,g}^{(\text{D7})} - r_{i,g}^{(\text{D0})}$. Each Blood Transcription Module (BTM) passing $\ge 60\%$ gene coverage is scored as the mean $\Delta r_{i,g}$ across measured member genes. Because ranking operates strictly within each individual sample, cross-platform intensity differences are eliminated without global batch correction.

## 2. Grouped Leakage Guard (`study`, `assay_platform`, `vaccine_platform`, `virus`)
All evaluations enforce participant- and study-level isolation. When holding out any domain (study, assay platform, vaccine route, or virus), every study overlapping the held-out domain is automatically purged from training. Median imputation, $z$-score standardization, and univariate $F$-statistic Top-$k$ module selection ($k = 10$) are fit strictly inside each outer training fold.

## 3. Decoupled Dual-View Engine & Baseline Anchoring (`vaxscope fast`)
To eliminate inner-CV model-selection variance and cut runtime by 10–128×, `vaxscope fast` fits two decoupled views inside each training fold:
- **Clinical view**: baseline clinical covariates ($X_{\text{clin}}$).
- **Joint view**: clinical covariates plus training-selected top-10 BTM rank-deltas ($[X_{\text{clin}}, X_{\text{BTM,top10}}]$).

Each view averages a strongly regularized linear estimator (`Ridge(alpha=50.0)` for regression; `LogisticRegression(C=0.02, max_iter=2000)` for classification) and 32 randomized trees (`ExtraTrees`, `min_samples_leaf=5`, `n_jobs=1`), followed by equal-weight view blending ($\hat{y} = 0.5\,\hat{y}_{\text{clin}} + 0.5\,\hat{y}_{\text{joint}}$). For continuous pre-existing immunity regression (e.g., seasonal influenza HAI), passing `--anchor <col>` models fold-change residuals $\Delta = y_{\text{post}} - y_{\text{pre}}$ and reconstructs $\hat{y}_{\text{post}} = y_{\text{pre}} + \hat{\Delta}$ at inference. For antigen-naive or floor/ceiling-truncated assays (e.g., primary SARS-CoV-2 mRNA or ceiling-truncated MMR IgG), omit `--anchor` (Direct mode).

## 4. Long-Term Durability & Orthogonal Multi-Omics Validation
VaxScope's fixed dual-view engine extends seamlessly to leave-one-cohort-out (LOCO) cross-vaccine durability prediction across D100–D365 endpoints (achieving mean AUROC 0.719 vs Random Forest 0.643 across 6 human vaccine cohorts, $n = 145$) and 1-year bulk RNA-seq IgG regression (Priorix MMR D365, $n = 39$). Consensus signatures discovered via 7-learner held-out permutation voting can be audited against independent bulk RNA-seq, ATAC-seq, and scRNA-seq evidence tables using `vaxscope evidence` (exact one-sided hypergeometric tests with global Benjamini–Hochberg FDR).
