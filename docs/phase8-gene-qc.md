# Phase 8 — Gene-level import and sample quality control

The [analysis plan](statistical-analysis-plan.md) calls for reviewing all 16 samples before inspecting differential statistics. This workflow stops at descriptive QC. The [primary review](phase7-review.md) explains why the expression concentration of the four 24 h HCI-2509 libraries warrants attention.

## Reproduce the import

In the clean Ubuntu checkout with Docker Desktop running, execute `bash scripts/gene_qc.sh`. Keep the Phase 6 transcript map and the Phase 7 output directories in place. The workflow rechecks all 16 quant.sf hashes, the map and the sample table. It leaves the reads and index untouched. The [140 and 190 bp quantifications](phase10-sensitivity.md#quantify-the-alternative-means) used the same FASTQs and index. The subsequent [gene-level refits](phase10-sensitivity.md#compare-gene-level-effects) also require the original gene QC and differential analysis directories.

Nextflow 26.04.9 runs two tasks in sequence. Each has a 4 CPU, 8 GiB and 20 minute limit. The preflight requires 38 GiB free on both Ubuntu and the backing Windows volume, including the 30 GiB reserve. The [pinned images](../metadata/gene_qc/images.json) contain tximport 1.38.2 and DESeq2 1.50.2. After image retrieval, the containers run offline. Small synthetic tests run before either study task. Repeating the command enables Nextflow cache reuse and creates a separate results directory.

## What gets measured

1. **Import.** Match 646,577 transcript IDs exactly, retaining versions and suffixes. Check transcript lengths and membership in the frozen gene map. Use [tximport](https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html) with `countsFromAbundance="no"`. Preserve counts, abundance and effective lengths for all 78,941 genes. Check each sample total against its archived Salmon estimate and mapped read count.
2. **Normalization.** Pass the full import to `DESeqDataSetFromTximport`. Verify sample order, rounding and the effective-length assay. Retain the subset of 20,131 annotated protein-coding genes with a positive rounded count in at least one sample. Record every decision. Apply median-of-ratios normalization with gene- and sample-specific length adjustments. The reported library factor is the sample component after accounting for relative effective length. Preserve the normalized dataset before fitting dispersions.
3. **Sample profiles.** Use [DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) for a blind variance-stabilizing transformation. Fit the dispersion trend for visualization with the intercept alone and retain messages about any automatic fallback. Compute centered, unscaled PCA across samples using the 500 genes with highest transformed variance, breaking ties by gene ID. Repeat with all retained genes to check sensitivity to feature selection. Use all retained genes for Pearson correlations and Euclidean distances.
4. **Review.** Compare sample positions with time, treatment, lane, depth, gene detection and the fraction of coding counts in the 100 most abundant coding genes per library. This fraction has a different denominator from the Phase 7 transcript measure. Check both lanes and inspect possible technical explanations. Verify suspected swaps against metadata. No sample is dropped automatically. The planned design remains `~ lane + time * drug` with rank five and 11 residual degrees of freedom.

## Outputs and interpretation

Each run writes under `../results/GSE104526/gene_qc/run.*/`. Nextflow work stays in `../work/gene_qc/`.

| File | Purpose |
| --- | --- |
| `inputs.json`, `trace.tsv` | Input identities, code revision and task records |
| `imported/genes.rds` | Complete gene estimates, gene annotations and sample metadata |
| `qc/gene_filter.tsv` | One decision per annotated gene |
| `qc/coding_normalized.rds` | DESeq2 object with counts and normalization factors |
| `qc/blind_vst.rds` | Transformed matrix for sample QC |
| `review.json` | Verified sample metrics, PCA scores, variance fractions, correlations, distances, session logs and output hashes |

Review the PCA and similarity matrices before deciding whether any library needs investigation. A cluster cannot establish the treatment-by-time interaction. The workflow produces no gene-level tests, rankings or pathway results.
