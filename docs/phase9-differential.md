# Phase 9 — Does the drug response change between 4 and 24 hours?

This workflow implements the [prespecified testing plan](statistical-analysis-plan.md) after the [sample review](phase8-review.md). The [human Reactome 98 mapping](../metadata/reactome/README.md) was committed at `cdedd4f` before gene testing. Pathway testing, the 16 omission fits and the alternative fragment-length runs remain separate.

## Run and verify

In the clean Ubuntu checkout, run `bash scripts/differential.sh /absolute/path/to/the/original/gene_qc/run.directory` with Docker Desktop running. Use the original run matching the [archived receipt](../metadata/gene_qc/review.json). The script checks the local `review.json` and `inputs.json`, the hashes of the QC outputs including `qc/coding_normalized.rds`, the transcript map and all 16 primary `quant.sf` files. It requires at least 38 GiB free in Ubuntu and on C, including the 30 GiB reserve.

The pinned [DESeq2 1.50.2](../metadata/gene_qc/images.json) and [apeglm 1.32.0](../metadata/de/apeglm.image) containers run offline after retrieval. The apeglm image corresponds to the BioContainers tag `1.32.0--r45ha27e39d_0`. First, both tools run on 1,200 simulated genes with known contrasts. These controls have no access to the study counts. Python recomputes intervals, Wald probabilities, contrast identities and both multiple-testing corrections. Only a passing control starts the two study tasks in Nextflow 26.04.9. Each task has a limit of 4 CPUs, 8 GiB and 20 minutes.

## Estimation and testing

Use the 17,845 retained genes and all 16 libraries in the Phase 8 DESeqDataSet. Preserve original rounded counts and gene-by-sample length and library normalization factors. The design is `~ lane + time * drug` with lane 1, 4 h and DMSO as reference levels. Check the five coefficient names, rank five, 11 residual degrees of freedom and contrast weights in each lane. Fit negative binomial models with a parametric dispersion trend first and record any automatic local fallback.

| Question | Coefficients in intercept, lane, time, drug, interaction order | Correction |
| --- | --- | --- |
| Change in log2 drug-to-vehicle ratio from 4 h to 24 h | 0, 0, 0, 0, 1 | Primary BH, independent filtering at alpha 0.05 |
| Drug vs vehicle at 4 h | 0, 0, 0, 1, 0 | Pooled secondary BH |
| Drug vs vehicle at 24 h | 0, 0, 0, 1, 1 | Pooled secondary BH |

Use the [DESeq2 numeric contrast](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#interactions) for the late sum so uncertainty includes covariance. Report unshrunken log2 effects, standard errors, pointwise 95% Wald intervals and two-sided p-values. The primary threshold is adjusted p ≤ 0.05. Preserve missing decisions for independently filtered genes. The two secondary tests have no independent filtering. Apply BH once across both times with denominator 35,690. No additional fold-change threshold applies.

Automatic count replacement is disabled. [DESeq2's Cook's rule](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#approach-to-count-outliers) remains enabled. Each distinct design row occurs twice. The native maximum requires three and is unavailable for every gene. Record the observed maximum across all columns, its sample and an additional diagnostic flag above 5.316 (99th percentile of F with 5 and 11 degrees of freedom). This flag triggers review only. Preserve all-zero group indicators and withhold interpretation of a ratio with both arms empty and any interaction involving such a ratio. Keep formal and interpretable totals distinct.

A failed coefficient fit triggers a retry with 1,000 Wald iterations. Unresolved convergence failures or unexpected missing Wald statistics stop release for review. The workflow retains an identifier list for persistent nonconvergence in the task directory. It never silently reduces a family.

## Display and outputs

The separate [apeglm](https://bioconductor.org/packages/release/bioc/vignettes/apeglm/inst/doc/apeglm.html) task uses the design, dispersion estimates, count matrix, log normalization offsets and interaction MLE and SE in natural-log units. It shrinks coefficient five using nbinomCR, converts back to log2 and flags unusable posterior summaries. These estimates are for effect-size ranking and display only. The [pathway analysis](phase11-pathways.md) ranked genes by the signed, unshrunken Wald statistic.

Each invocation writes to `../results/GSE104526/differential/run.*/`. The original run directory contains `fit/model.rds` and `fit/ape_input.rds`. Keep this directory and the gene QC run for the [sensitivity checks](phase10-sensitivity.md). A verified `review.zip` contains three full result tables, design, contrasts, independent-filter curve, per-gene dispersion and influence diagnostics, normalized counts, display estimates, package sessions, trace, logs and hashes. Review MA plots, dispersion, concentration, the influence flags and the relationship between the three contrasts before making biological claims. Do not remove the original FASTQs, reference index or primary quantifications.
