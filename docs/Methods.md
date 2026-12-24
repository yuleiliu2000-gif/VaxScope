# VaxScope v0.5.0 — Technical Methods & Architecture

VaxScope is a leakage-guarded Python framework for cross-cohort vaccine antibody prediction, long-term durability modeling, zero-refit single-subject (`n = 1`) projection, and independent multi-omics interpretation.

---

## 1. End-to-End Ingestion (`vaxscope prep` & `vaxscope score`)

### 1.1 FASTQ and Count-Matrix Harmonization (`vaxscope.prep`)
`vaxscope prep` accepts a sample sheet (`id, sample_id, visit[, r1, r2]`) and either:
- **FASTQ mode**: Generates and optionally executes reproducible trimming and quantification commands (`fastp` followed by `salmon quant --validateMappings` or `STAR` + `featureCounts`), with `--dry-run` exporting an auditable `run_fastq_pipeline.sh` and `prep_plan.json`.
- **Count/TPM matrix mode (`--counts`)**: Aggregates duplicate gene symbols, applies library-size CPM normalization ($\text{CPM}_{i,g} = 10^6 \cdot c_{i,g} / \sum_{g'} c_{i,g'}$), averages technical replicates per `(id, visit)`, and converts profiles strictly within each sample into fractional percentile ranks $r_{i,g}^{(t)} \in (0, 1]$.

### 1.2 Within-Sample Rank and Paired Rank-Delta Encoding
For each participant $i$ and time point $t$, finitely measured genes are mapped to within-sample fractional percentile ranks $r_{i,g}^{(t)} \in (0, 1]$. When both baseline (`D0`) and follow-up (`D7`) visits are present, VaxScope computes paired transcriptional deltas $\Delta r_{i,g} = r_{i,g}^{(\text{D7})} - r_{i,g}^{(\text{D0})}$; for single-visit cohorts, $r_{i,g}^{(t)}$ is used directly. Within-sample rank normalization is invariant to arbitrary strictly monotone sample-wise scaling or assay-level monotonic transformations, requires no cross-sample batch parameter estimation, and operates identically on cohorts and single new subjects (`n = 1`).

---

## 2. Three-Tier Module Engineering & Automated Functional Annotation (`vaxscope.modules`)

To capture both prior immunological knowledge and unannotated cohort-specific programs without test-set leakage, VaxScope supports three modular feature tiers:

1. **Tier 1 — Prior Blood Transcription Modules (`module__*`)**: Predefined gene sets passing $\ge 60\%$ gene coverage and $\ge 5$ observed genes, scored per participant as the arithmetic mean of member ranks (or $\Delta r_{i,g}$).
2. **Tier 2 — Single-Sample Unsupervised Clustered Modules (`sclust__SC*`)**: Inside each training fold (label-free), each training sample independently clusters its candidate genes via deterministic K-means on its 1D rank or 2D `(rank_D0, delta_rank)` profile. Cross-sample gene co-clustering affinity $A_{g,g'} = \frac{1}{N_{\text{tr}}}\sum_{i=1}^{N_{\text{tr}}} \mathbb{I}[c_i(g) = c_i(g')]$ is clustered via average-linkage hierarchical clustering ($d = 1 - A$) into locked supplementary gene lists (`SC1..SCm`) that project onto held-out cohorts or `n = 1` subjects without refitting.
3. **Tier 3 — Multi-Sample Unsupervised Co-Expression Modules (`mclust__MC*`)**: Inside each training fold (label-free), gene-gene Pearson correlation $R$ across training participants defines correlation distance $d = 1 - R$, partitioned by average-linkage hierarchical clustering into locked co-expression modules (`MC1..MCm`).
4. **Automated Functional Annotation (`annotate_modules`)**: Discovered modules are annotated against standard GMT libraries (GO, Reactome, BTM) intersected with the measured gene universe $U$ via one-sided hypergeometric survival tests, followed by global Benjamini–Hochberg FDR correction across all tested `(module, term)` pairs.

---

## 3. Unified Outcome Definitions (`make_response_labels`)

- **3-Tier Responder Classification**: Participants with $\ge 4\times$ post/pre titre fold-change ($\Delta \log_2 \ge 2$) are labeled High (`1`), participants with $< 2\times$ fold-change ($\Delta \log_2 < 1$) are labeled Low (`0`), and intermediate $2\text{–}4\times$ responders are excluded from primary binary training/evaluation to eliminate assay-noise ambiguity (configurable via `high_fold`, `low_fold`, and `min_per_class = 5` evaluability gate).
- **Continuous Peak & Durability Regression**: Finite continuous antibody outcomes (e.g., $\log_2$ HAI, ELISA IgG, neutralization EC50/IC50) modeled directly from RNA features or with optional baseline anchoring (`--anchor`).

---

## 4. Leakage-Guarded Grouped Holdout (`study`, `assay_platform`, `vaccine_platform`, `virus`, `within`)

All cross-cohort evaluations enforce participant- and study-level isolation (`vaxscope.core.splits`):
- When holding out any domain (`study`, `assay_platform`, `vaccine_platform`, or `virus`), every study overlapping the held-out domain is purged from training.
- Median imputation (`SimpleImputer`), zero-variance pruning (`VarianceThreshold`), $z$-score standardization (`StandardScaler`), Tier-2/Tier-3 unsupervised module discovery, and univariate $F$-statistic Top-$k$ selection ($k = 10$ default) are fit strictly inside each outer training fold.
- Single-cohort internal validation (`vaxscope rna --axis within`) uses repeated $K$-fold CV strictly separated from cross-study generalization estimates.

---

## 5. Multi-Track Modeling Engines (`vaxscope.engine`)

All models run deterministically with single-threaded BLAS (`threadpoolctl.threadpool_limits(limits=1)`) for reproducible timing and numerical stability.

### 5.1 Track 1 — VaxScope Core (`--mode core`)
An equal-weight 50/50 ensemble combining:
- **Regularized Linear Learner**: `LogisticRegression(C=0.5, max_iter=2000)` for classification or `Ridge(alpha=50.0)` for regression.
- **Randomized Tree Ensemble**: 32 `ExtraTrees` estimators (`min_samples_leaf=5`, `n_jobs=1`).

On 9-study influenza LOSO benchmarks, `VaxScope Core` executes in **0.26 s** (RNA-only classification, mean Brier **0.2399**, unique Pareto optimum dominating 10/10 external tools) and **0.45 s** (anchored regression, mean MAE **1.4615**, dominating 9/10 external tools).

### 5.2 Track 2 — 7-Family Best & Consensus Engines (`--mode best|consensus|all`)
A curated 7-family learner bank covers complementary inductive biases:
- **Classification**: `logit` (L2 Logistic Regression), `lda` (shrinkage LDA), `nb` (Gaussian Naive Bayes), `rf` (Random Forest), `extra` (ExtraTrees), `boost` (HistGradientBoosting), and `mlp` (2-layer tanh MLP).
- **Regression**: `ridge`, `enet` (ElasticNet), `svr` (RBF SVR), `rf`, `extra`, `boost`, and `mlp`.

- **`best`**: Selects the single family minimizing inner-fold loss (Brier for classification; MAE for regression) strictly inside outer training studies/folds.
- **`consensus`**: Aggregates all 7 families via mean predicted probability + majority vote (`>= 4/7` High votes) for classification, or median prediction for regression.

### 5.3 Optional Baseline Anchoring (`--anchor`) & Clinical Dual-View (`fast`, `--use-clinical`)
- **Primary mode (RNA-only)**: Uses only RNA features (`module__*`, `sclust__*`, `mclust__*`, `gene__*`).
- **Optional `--anchor <col>`**: Models fold-change residuals $\Delta = y_{\text{post}} - y_{\text{pre}}$ during training and reconstructs $\hat{y}_{\text{post}} = y_{\text{pre}} + \hat{\Delta}$ at inference. Recommended when pre-vaccination titres are measured on the same scale with strong pre-existing immunity; omitted (direct mode) for antigen-naive or ceiling-truncated assays.
- **Compatibility dual-view (`vaxscope fast` & `benchmark`)**: Preserves the v0.3–v0.4 decoupled clinical-only vs joint clinical+RNA comparison and equal-weight view blending (`blend`).

---

## 6. Locked Portable Bundles & Single-Subject (`n = 1`) Inference (`vaxscope fit` / `predict`)

`vaxscope fit` locks the training-derived feature columns, preprocessing pipeline (`SimpleImputer`, `VarianceThreshold`, `StandardScaler`), `SelectKBest` indices, fitted Core + 7-family models, and optional Tier-1/2/3 gene sets into a versioned portable `.pkl` bundle plus a human-readable `.json` manifest. `vaxscope predict` scores either a full external cohort or a single new subject (`n = 1`) with zero refitting (~50 ms/subject on CPU), missing-column safety (imputed from locked training medians), and transparent per-family probabilities alongside Core and Consensus outputs.

---

## 7. Independent Gene-Set & Multi-Omics Validation (`vaxscope evidence`, `vaxscope omics`)

- **`vaxscope evidence`**: Intersects module members with the full tested gene universe per `(modality, contrast)` and applies one-sided hypergeometric tests with global BH FDR correction. Hit-only gene lists without background non-hits are rejected.
- **`vaxscope omics`**: Runs modular paired differential contrasts, directional enrichment, multi-layer gene concordance, bigWig browser tracks, strand-oriented TSS accessibility profiles, and `.hic` contact maps (see [Omics.md](Omics.md)). Multi-omics analyses are strictly decoupled from predictive model fitting and serve as independent biological audits.
