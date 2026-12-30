# Phase 13 | Scientific and technical audit

**30 December 2026.** The [approved report snapshot](https://github.com/farooq-abdelmalek/neuroblastoma-drug-response-rnaseq/tree/9460f4f8e4273cbe97813f930895d52c180f98b5) passes the numerical checks below. No discovery, sample, contrast or threshold changed. The interpretation of MYCN needed more context.

## Where the evidence stops

The fitted MYCN drug-to-vehicle RNA ratio fell from 0.814 at 4 h to 0.591 at 24 h. The interaction was −0.463 log₂ units (pointwise 95% CI −0.557 to −0.368). It remained between −0.487 and −0.436 after any single omission. The 140 and 190 bp fits gave −0.461 and −0.462.

[Gupta et al., Figure 8B–C and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5839410/) reported no significant MYCN change by quantitative RT-PCR at 24 h and no decrease in MYCN protein in NGP cells at 48 h. Compare the RT-PCR finding to our **24 h** RNA result. It leaves the decrease unconfirmed across assays. The western blot measured a different molecule at a later time. Neither assay tested the interaction. The available evidence cannot explain the difference or establish that the assays disagree statistically.

The [report](../report/study.qmd) and [overview](../README.md) now give this qualification alongside the MYCN example. The overview also closes an outdated follow-up note on two high-duplication libraries. Both remained in the study after [review](phase7-review.md).

## Checks against the plan

The [statistical plan](statistical-analysis-plan.md) was preserved at commit `022fb62`. Its title records the proposal stage. [Decisions](decisions.md) record approval and subsequent implementation. The lane adjustment followed the crossed-block provision. The [Reactome freeze](../metadata/reactome/README.md) preceded the differential tests. The acquisition route changed after ENA transfers failed. The [SRA audit](phase4-acquisition.md) records the source objects, regenerated FASTQs and checksums.

| Check | Result from the archived evidence |
|---|---|
| Sample map and design | 16 distinct runs and sample IDs, 340,194,313 reads, two libraries per group per lane. Rank five, 11 residual degrees of freedom. Rank remained five after every omission. |
| Primary family | 17,845 genes. Reconstructing the filter gave a mean count threshold of 2.7463 and left 14,039 tests. Of 6,294 discoveries, 3,153 were positive and 3,141 negative. The 3,806 filtered rows retain missing adjusted values. |
| Secondary family | One correction over 35,690 tests gave 3,023 calls at 4 h and 7,930 at 24 h. Of 5,710 late-only calls, 1,471 lacked an interaction call, including 26 filtered rows. |
| Influence and missingness | No primary call had both arms empty at a harvest. Only KLF5 overlapped the 14 high Cook's distance flags. Omitting SRR6127400 moved its interaction from −2.296 to −0.372. Avoid relying on its magnitude. |
| Sensitivity | In all 16 omissions, 6,292 original calls kept their sign and 5,272 retained significance. With both alternative fragment means, 6,291 kept their sign and 5,787 retained significance. These are separate comparisons on the same samples. |
| Exploratory pathways | Reconstructed 1,403 eligible sets, observed scores, ordered leading edges and BH adjustments. There were 415 calls, 389 positive and 26 negative. The G2/M and TP53 leading edges shared 16 genes. The [overlap review](phase11-pathways.md) explains why these calls cannot be counted as independent mechanisms. |

### What was recalculated

The [base R audit](../scripts/audit_study.R) uses a separate implementation within the project. It reads exported tables directly. It reconstructs the filter grid and smoothed rejection curve, checks the effect difference, derives Wald statistics, two-sided probabilities and intervals from estimates and standard errors, and applies [BH correction](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html) to the specified families. It computes a weighted running sum at every rank from the frozen mapping. See the [DESeq2 filtering method](https://rdrr.io/bioc/DESeq2/src/R/results.R) and [fgsea documentation](https://bioconductor.org/packages/release/bioc/html/fgsea.html).

This is internal verification. It uses the estimated coefficients, standard errors, normalization outputs and fgsea simulation results as inputs. It cannot verify the original culture independence, repeat the FASTQ-to-model workflow, re-estimate the covariance matrix, regenerate Monte Carlo probabilities or provide independent biological replication. No external reviewer has signed off.

## Reproduce the checks

Use a full checkout, base R 4.6.1 and Python 3.12. The commands below work offline from the project root. Install Pillow to include the figure tests.

```bash
Rscript --vanilla tests/check_design.R metadata/GSE104526_design.tsv
Rscript --vanilla tests/check_lane_design.R
Rscript --vanilla tests/check_audit.R
Rscript --vanilla scripts/audit_study.R
python3 tests/check_git_hygiene.py
python3 -m unittest discover -s tests -p 'test_*.py'
python3 scripts/study_report.py --check
```

The public checkout verifies omission directions from the archived ranges. The Python report check uses the [retention histogram](../metadata/omission/retention.json) for the 5,272 figure. To recompute that count from all 16 individual tables, supply the original [Phase 10A](phase10-sensitivity.md) review ZIP, whose SHA-256 must match the histogram's export hash. Both checks ran during this audit.

```bash
python3 scripts/review_omission.py /path/to/omissions/run.directory/review.zip
Rscript --vanilla scripts/audit_study.R /path/to/omissions/run.directory/review.zip
```

The audit compared all 25 Phase 9 ZIP members with the tracked reconstruction and checked the original omission, fragment and enrichment exports. The local Python suite passed all 261 tests. The manual [GitHub workflow](../.github/workflows/evidence.yml) covers Python checks only. No manual run was found for the approved Phase 12 commit. A hosted pass remains unverified.

### Report provenance

With [Quarto 1.10.18](phase12-report.md), a fresh checkout of `9460f4f` rebuilt the approved HTML byte for byte. The revised wording and date change the HTML digest. The embedded gene records and five PNGs remain byte-identical. These digests describe the tested Windows environment.

| HTML version | SHA-256 |
|---|---|
| Approved Phase 12 | `64342b566681434a9a4ba7a3a737bd7b79b02d456f5e472aa27627888367dec7` |
| Phase 13 clarification | `66605429851bb054abbae0a02482c9cf3de98ac07e73aa5a2dc49d6f7d5834c0` |

Before release, choose a code license, retain the third-party attribution and label the scope of reproduction accurately. The audit makes no release or storage changes.
