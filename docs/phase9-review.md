# Phase 9 | How did the HCI-2509 response change over time?

In [GSE104526](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104526), **6,294 genes showed evidence that the relative response to HCI-2509 differed between 4 and 24 hours** at a 5% false discovery rate (FDR). The test compares treated NGP cells with time-matched DMSO controls, then asks whether that ratio changed. Each group contributes four libraries, split evenly across two lanes.

![Effects at both times with interaction estimates and confidence intervals](figures/interaction-effects.png)

## Reading the effects

Divide the drug-to-control ratio at 24 h by the ratio at 4 h and take the base-2 logarithm. A positive interaction means the ratio rose. A negative interaction means it fell. A value of +1 means the ratio doubled. The time points represent different samples.

| Gene | Drug / DMSO at 4 h | Drug / DMSO at 24 h | Interaction, log2 (95% CI) | Adjusted p for interaction |
|---|---:|---:|---:|---:|
| MYCN | 0.814 | 0.591 | −0.463 (−0.557, −0.368) | 2.22 × 10⁻²⁰ |
| CDKN1A | 0.614 | 0.845 | +0.460 (+0.245, +0.675) | 1.27 × 10⁻⁴ |
| TP53 | 0.980 | 1.444 | +0.559 (+0.409, +0.708) | 3.86 × 10⁻¹² |
| PGK1 | 1.559 | 3.607 | +1.210 (+1.128, +1.292) | 1.85 × 10⁻¹⁸⁰ |

For MYCN, relative expression was about 19% below control at 4 h and 41% below control at 24 h. CDKN1A remained below control at both times. Its positive interaction reflects a smaller gap at 24 h. Figure 13 and the table use examples chosen after inspection to illustrate directions. Intervals are pointwise unshrunken Wald intervals. Gene expression alone cannot establish protein activity, direct regulation or drug mechanism.

## How many genes passed each test?

All 17,845 retained protein-coding genes had a primary Wald p-value. DESeq2's independent filter set aside 3,806 low-count genes at a mean normalized count threshold of 2.7463. Their adjusted interaction results remain missing. Benjamini-Hochberg (BH) correction covered the remaining 14,039. The two secondary tests share one separate BH correction across 35,690 hypotheses.

| Question | Adjusted results | Discoveries at 5% FDR | Positive | Negative |
|---|---:|---:|---:|---:|
| Primary change in drug response | 14,039 | **6,294** | 3,153 | 3,141 |
| HCI-2509 vs DMSO at 4 h | 17,845 | 3,023 | 1,506 | 1,517 |
| HCI-2509 vs DMSO at 24 h | 17,845 | 7,930 | 3,949 | 3,981 |

In the last two rows the sign describes treated cells relative to control at that time. The larger discovery count at 24 h alone cannot establish a change in response. The [interaction term](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#interactions) tests that change directly.

| Significant time-specific comparisons | Genes | Significant interaction | Adjusted interaction p > 0.05 | Interaction filtered |
|---|---:|---:|---:|---:|
| Both times | 2,220 | 1,382 | 837 | 1 |
| 4 h only | 803 | 429 | 370 | 4 |
| 24 h only | 5,710 | 4,239 | 1,445 | 26 |
| Neither | 9,112 | 244 | 5,093 | 3,775 |

For example, 1,471 of the 5,710 genes significant only at 24 h lacked a significant interaction. Conversely, 244 genes showed an interaction even though neither separate comparison met the secondary threshold. These overlaps describe the lists. They carry no additional subgroup FDR guarantee.

## Effect size and expression level

![MA plots comparing effect estimates with mean normalized expression](figures/de-ma.png)

Among discoveries, the median absolute interaction was 0.579 log2 units before shrinkage and 0.532 after shrinkage. In total 1,343 unshrunken estimates had magnitude at least 1, compared with 1,058 using apeglm. These are descriptive counts. The [prespecified plan](statistical-analysis-plan.md) uses no extra effect-size threshold.

The MA plots show that the direction varies with mean expression. Across all fitted genes, about 61% of those with mean counts above 1,000 had positive interactions, compared with 42% below 10. The [sample review](phase8-review.md) also found concentration of counts in treated 24 h libraries. Both observations warrant caution about composition. These values describe relative abundance. They cannot establish a change in total RNA per cell.

![Volcano plots showing effect size and adjusted evidence for all three contrasts](figures/de-volcano.png)

Figures 14 and 15 show genes with adjusted values for each comparison. Estimates beyond ±4 are placed on the edges. Figure 15 compresses the vertical spacing using log(1 + y), where y is −log10 adjusted p. Values above 200 appear at the top. Numerical zeros arise from finite precision.

The rings in Figure 15 identify the largest absolute Wald statistic among discoveries in each direction per panel. Versioned gene IDs break ties. The numbers next to the selected genes report unshrunken log2 effects. This rule uses the original statistics even where the plotted points reach the upper edge.

## Model checks and limits

The [workflow](phase9-differential.md) fit a lane-adjusted model with five coefficients and 11 residual degrees of freedom. The dispersion trend was parametric. All fits converged without retry. All apeglm summaries were usable. An independent Python audit reconstructed the design and contrast weights, checked the Wald tests and intervals, recalculated both BH corrections and matched the normalized profiles to Phase 8. This verifies the reported calculations without fitting a second model.

![Dispersion trend and KLF5 control counts](figures/de-diagnostics.png)

Each unique combination of lane, time and drug occurs twice. [DESeq2's automatic Cook's screening](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#approach-to-count-outliers) needs at least three replicates of a design row. We therefore also inspected all 16 columns using the planned F(5,11) 99th percentile of 5.316. Fourteen genes exceeded it. Only **KLF5** also met the interaction threshold (log2 interaction −2.296, adjusted p 0.0308). Its 24 h DMSO library SRR6127400 had a normalized count of 621.5 versus 25.7–61.6 in the other controls. The [single-library omission checks](phase10-sensitivity.md#phase-10a-results) subsequently showed how strongly this observation influenced the KLF5 estimate. No counts were replaced and no samples excluded.

At least one time point had zero counts in both arms for 978 genes. None were primary discoveries. Sixteen discoveries had an entire group with zero counts. Treat their estimated magnitudes cautiously, especially when ranking genes by size.

![Selected gene profiles with sample lanes and interaction estimates](figures/de-heatmap.png)

Figure 17 selects the 12 largest absolute Wald statistics and the eight largest absolute [apeglm](https://doi.org/10.1093/bioinformatics/bty895) estimates among discoveries. A large estimate can have considerable uncertainty. Shading compares libraries within a row using standardized log2(normalized count + 1). The right column reports the original interaction. Selection and display use the same observations, so the heatmap provides no independent validation.

## Reproduce the review

From a full checkout, run the following commands. The first two use the Python standard library. The last requires [Pillow and fonts](figures/README.md).

```bash
python3 scripts/review_de.py --export ../phase9-genes.tsv
python3 tests/test_review_de.py
python3 scripts/plot_de.py
```

The [archive](../metadata/de/) preserves the full result tables as XZ-compressed TSVs, normalized counts split by group and a receipt with hashes, design, filter curve, logs and sessions. The audit reconstructs the original normalized table in run order. The combined export uses versioned gene IDs as keys with symbols from the [verified GENCODE v50 GTF](../metadata/reference/primary_report.json). It places discoveries first and ranks within each set by absolute shrunken effect. The interaction discovery column identifies the primary list. The [Reactome analysis](phase11-pathways.md#inputs-and-eligibility) ranked all eligible genes by the original signed Wald statistic, including those without an adjusted gene-level P value.

The analysis ran at revision `3bd0d2e` after the [Reactome freeze](../metadata/reactome/README.md). With the original WSL run directory, add `--local /absolute/path/to/run.directory` to check the original ZIP, fitted model and local artifacts. To verify the archive against the original inputs, run `python3 scripts/review_de.py --rebuild /path/to/review.zip /path/to/gencode.v50.primary_assembly.annotation.gtf.gz`. The fitted objects stay outside Git.

The [Phase 10 review](phase10-sensitivity.md) reports the 16 omission fits and both alternative single-end fragment lengths. The original interaction list is unchanged. The [Phase 11 results](phase11-pathways.md#results) describe enrichment across the full ranked gene set.
