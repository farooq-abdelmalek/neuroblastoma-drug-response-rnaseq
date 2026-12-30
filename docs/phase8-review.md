# Phase 8 review — Gene expression profiles

**27 December 2026.** The sample review retained all 16 libraries and the planned lane adjustment for the drug-by-time test. At the time of this decision, no differential statistics, gene rankings or pathway results had been examined.

## From transcript estimates to coding genes

The [archived summary](../metadata/gene_qc/review.json) comes from revision `5475c7b`. The two R 4.5.2 containers ran tximport 1.38.2 and DESeq2 1.50.2. All 646,577 targets reconciled to 78,941 genes. Across libraries the estimates sum to 316,130,866.805 against 316,130,867 mapped reads. The largest per-library difference was 0.172 reads, consistent with rounded Salmon output. No sample changed position in the design.

Of 20,131 annotated protein-coding genes, 2,286 had zero counts in every sample after rounding. The remaining 17,845 form the coding set before statistical filtering. The complete import retains noncoding and all-zero genes. The sample component of the length-adjusted normalization factors ranges from 0.828 to 1.322. The recorded blind transformation reported no fallback.

## Sample structure

![The DMSO samples overlap across time. The treated groups occupy distinct regions at 4 and 24 hours.](figures/sample-pca.png)

The leading two components explain 53.68% and 9.91% of variance among the 500 most variable coding genes. With all 17,845 retained genes they explain 51.91% and 8.71%. Across gene selections, absolute Pearson correlations of corresponding scores are 0.995 and 0.981. These are checks on feature selection using the same samples. PCA signs are arbitrary.

Lane has little linear association with the leading two axes (absolute correlations below 0.06 for both selections). PC3 shows a lane association (absolute correlations 0.674 and 0.771, respectively) and explains 4.84% and 4.77%. Sequencing depth also correlates with PC3 (absolute correlations 0.495 and 0.321). These descriptive associations cannot isolate a technical cause. Both lanes contribute two samples to each group. The analysis retained the full-rank design `~ lane + time * drug` with 11 residual degrees of freedom.

## Replicate agreement

![The strongest similarities include controls at different time points. The four treated 24-hour libraries cluster together.](figures/sample-correlation.png)

The 24 within-group pairs have a median Pearson correlation of 0.99416 (range 0.99298–0.99503) and median Euclidean distance of 33.72. The 96 between-group pairs have medians of 0.98642 and 51.72. Pairwise comparisons share libraries and are descriptive. Some DMSO libraries have their closest neighbor at the other time point. The highest correlation across distinct samples is 0.99532 between SRR6127391 and SRR6127394, both DMSO on lane 1.

For HCI-2509 at 24 h, the largest within-group distance is 37.77 and the smallest distance to another group is 57.94. For HCI-2509 at 4 h these distances are 35.25 and 36.66. Each treated sample is closest to another sample in its own group. These profiles give no independent evidence of a swap. They cannot authenticate sample identity.

## Library composition

![All four late treated libraries have a higher top-100 share, fewer detected genes and lower normalized medians.](figures/gene-composition.png)

| Per-library measure | HCI-2509 at 24 h (4) | Other libraries (12) |
| --- | ---: | ---: |
| Top 100 coding genes, share of rounded coding counts | 25.31–26.78% | 21.32–22.99% |
| Coding genes with positive rounded counts | 14,850–14,913 | 15,115–15,616 |
| Median normalized count | 213.8–220.9 | 239.7–248.0 |
| 90th percentile normalized count | 2,207–2,292 | 2,067–2,143 |

The top 100 are selected separately per library. The [Phase 7 shares](phase7-review.md) used transcripts and a different denominator. The 12-library column is a descriptive range only. It does not define a control group for inference.

The two libraries with the highest duplication, SRR6127402 and SRR6127403, resemble the other two treated 24 h libraries on the opposite lane. Their group spans both lanes and overlaps the other samples in sequencing depth. Dropping these libraries would remove half the replication in that group without an independent technical reason.

The distribution shifts even after normalization. A concentrated library leaves fewer reads for low-abundance transcripts, which can lower detection. Biological changes, library complexity and composition can all contribute. The counts cannot establish a change in absolute RNA per cell. The analysis retained the prespecified normalization. The [model review](phase9-review.md#model-checks-and-limits) examined diagnostics and influence. The formal interaction test addressed time dependence for individual genes.

## Reproduction

- [Import and QC workflow](phase8-gene-qc.md) and [statistical plan](statistical-analysis-plan.md).
- Run `python3 scripts/review_gene_qc.py` from the repository root. The audit checks provenance, totals, matrix symmetry, score centering, orthogonality and variance. It also recovers the centered sample Gram matrix from squared distances and checks the first five all-gene PCA axes against it.
- Add `--local /absolute/path/to/run.directory` for the original WSL run. This checks all 20 recorded artifacts, the input receipt, the installed gene map and the 16 quantification tables against archived hashes. Regenerated runs have separate receipts and timestamps.
- Run `python3 scripts/plot_gene_qc.py` for Figures 10–12. The plotted summaries contain no gene names or differential statistics. The [140 and 190 bp sensitivity analyses](phase10-sensitivity.md#results-across-fragment-lengths) used the original FASTQs and index. Keep both for any repeat quantification.
