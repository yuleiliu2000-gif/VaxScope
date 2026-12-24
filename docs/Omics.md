# Optional molecular analyses

[English README](../README.md) · [中文使用指南](README_zh.md)

See the [worked examples](../README.md#10-optional-multi-omics-analyses-and-plots). All tabular inputs are CSV with headers. Use a new output directory for each run. The program reads processed data locally. It does not perform alignment, peak calling, liftover or cross-study batch correction.

## Contrasts and gene sets

Choose either source below. Include **all tested genes**, including negative results. Use harmonized identifiers and meaningful, unique layer names.

- `--paired` accepts gene,layer,donor,before,after. Each row is one matched pair on an appropriate analysis scale. Supply ≥3 independent donors with nonconstant differences for every gene and layer. A two-sided one-sample t-test on after minus before assumes approximately normal differences. The reported effect is their mean. Aggregate technical replicates first. For small samples, inspect donor consistency and verify robustness with a design-specific analysis.
- `--effects` accepts gene,layer,effect,p with one finite effect and one raw P value per gene and layer. This allows count models or covariate-adjusted contrasts to be run upstream. No new differential fit is performed for this input. A single Benjamini–Hochberg (BH) correction covers all supplied tests. Filtering before import changes the correction family.

For `enrichment`, provide module,gene pairs with `--sets` (pathway names can replace module names). For each layer and direction, a hit has the corresponding sign and q ≤ `--alpha` (default 0.05). Each module is intersected with all genes tested in that layer. The one-sided hypergeometric tail uses that layer's universe. A separate global BH correction spans the finite module-by-layer-by-direction tests. The dot panel shows up to `--top` rows by q. Gene correlation can affect this test.

For `joint`, supply ≥2 layers with ≥3 complete genes. All correlations use the same complete intersection. Spearman coefficients summarize gene-level effect association without treating genes as independent replicates. `positive` and `negative` count effect signs, `supported` counts layers meeting the q threshold, and `concordant` requires strict agreement in sign across all layers. Sorting prioritizes sign agreement, then more supported layers, then smaller maximum q. Ties preserve the input pivot order. This is a descriptive ranking without a combined P value. Layer columns can represent different biological contrasts. Inspect their directions and measurement scales before interpreting agreement.

When sets are supplied, scatter highlights their union and clustering selects its leading genes. Otherwise scatter highlights concordance and all complete genes are eligible. Clustering requires at least two eligible genes, standardizes each layer over all complete genes (sample SD), then uses Euclidean distance and average linkage on up to `--top` selected genes (default 20, range 2–100). Input order determines numbered volcano and pair panels.

## Genome data

- Use one `--track LABEL=local.bw` per track, up to eight. Start the label with a letter and use letters, numbers, dot, underscore or hyphen. Provide `--assembly` for all positional analyses. BigWig headers give chromosome sizes but do not prove genome build. Verify provenance before running.
- `--sites` takes gene,chrom,tss,strand with one representative transcript per gene. Use a zero-based TSS base (positive strand start or negative strand end minus one) and + or - strand. Profiles span `--flank` bases per side (default 2,000) and `--bins` equal bins (default 80). Columns are oriented bin starts relative to the TSS boundary. Missing bins remain missing, grey on the heatmap. Means use recorded bases only, then average sites with measured signal. Sites are ordered by decreasing first-track mean for display. The browser marks TSSs within the chosen region and thins dense text labels.
- `--region chr:start-end` uses a zero-based start and exclusive end. The browser shows exact bigWig bin means in source units. For Hi-C choose a stored `--resolution` in bp (default 5,000), with aligned boundaries and 2–1,500 bins. Use a local .hic and the exact chromosome spelling in the file. `--normalization NONE` returns raw contacts. A named normalization requires stored weights. The heatmap shows ln(1 + contact), while the CSV retains the requested matrix before transformation. No loops, compartments or causal effects are inferred.
- Use `--plots none` (default), `all` or comma-separated active panels. Choose `--formats pdf,png,svg` or a subset. Keep the input files, run.json, package versions, reference build and study definitions together. The manifest can contain local paths.
