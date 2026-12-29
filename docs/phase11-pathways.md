# Phase 11 · Exploratory Reactome enrichment

Do genes in a pathway tend to have more positive or more negative drug-by-time interactions than the rest of the ranked genes? The two focal pathways were named in [section 6 of the plan](statistical-analysis-plan.md) before the expression tests.

## Inputs and eligibility

The [input audit](../metadata/reactome/ranking.json) reconstructs the Phase 9 interaction table at the primary 150 bp assumption and checks the original archived evidence. All 17,845 protein-coding genes have finite signed Wald statistics and valid raw P values. Version removal yields 17,845 unambiguous human Ensembl gene IDs. The workflow stops on a collision or an invalid test.

- Keep all 3,806 genes filtered from gene-level multiple testing. The ranking uses the unshrunken interaction statistic, without a significance cutoff.
- Sort from largest to smallest, then by ascending Ensembl ID. There are 877 genes in tied groups and 768 repeated nonzero values beyond the first in each group (4.30% of the ranking by the fgsea convention). Ties may affect the leading edge. The script checks the order in R before testing.
- Keep the 7,548 genes with no Reactome assignment in the ranking. The other 10,297 genes match the [frozen human mapping](../metadata/reactome/README.md).
- Flag 978 genes with no counts in either arm at one or both times. They meet the ranking rule. Withhold individual biological interpretation of those interactions even when they contribute to enrichment.

| Reactome v98 pathway | Mapped genes before intersection | Ranked genes |
|---|---:|---:|
| [Transcriptional Regulation by TP53](https://reactome.org/content/detail/R-HSA-3700989) | 424 | 356 |
| [G2/M Checkpoints](https://reactome.org/content/detail/R-HSA-69481) | 171 | 155 |

Of 2,843 pathways, 1,408 have fewer than 15 ranked genes and 32 have more than 500. Both focal sets qualify among the remaining **1,403 tests**. Their inclusion says nothing about statistical significance.

## Run and audit

From the repository in Ubuntu with Docker Desktop running, use `bash scripts/pathways.sh`. The workflow rebuilds all inputs from tracked evidence. It requires no FASTQs, index or sample-level refits. It checks for 34 GiB free on the project and Windows volumes to preserve the 30 GiB reserve and allow for the image and workspace. One offline Nextflow task uses one CPU, at most 4 GiB RAM and a 30-minute task limit. The limit excludes image download and setup.

[fgseaMultilevel](https://bioconductor.org/packages/release/bioc/vignettes/fgsea/inst/doc/fgsea-tutorial.html) runs in the digest-pinned BioContainers image for fgsea 1.36.2 (build 1.36.2--r45ha27e39d_0). The signed standard score has weight 1. The seed is 104526 with one serial worker. Numerical settings fixed before testing are sampleSize 101, nPermSimple 10,000 and eps 0. Record log2err and warnings for reviewing Monte Carlo uncertainty, especially near the decision boundary. Missing error estimates need individual review.

Apply Benjamini–Hochberg correction once across all 1,403 pathways at 5% exploratory FDR. Python checks the full test family, every weighted running-sum score, ordered leading edge and adjusted P value. The normalized enrichment scores and null probabilities come from fgsea. The output under `../results/GSE104526/pathways/run.*/review.zip` includes the ranking and annotation flags, all set sizes, eligible memberships, full results, grouping links, software versions, trace and checksums. Report both focal results regardless of significance.

## Interpretation

A positive score places pathway genes toward the end with larger increases in the drug-to-control ratio from 4 h to 24 h. A negative score places them toward larger decreases. A shift toward less repression can give a positive interaction. Neither sign establishes biochemical pathway activity. The leading edge contains the members contributing to the extreme of the running score.

After correction, link significant pathways of the same sign if they share a leading-edge gene and one is an ancestor of the other, or if their leading-edge Jaccard similarity (intersection divided by union) is at least 0.50. Connected components summarize overlap, including indirect links. Their identifier is the lexicographically first pathway ID. These descriptive groups leave all tests and adjusted values intact. Multiple overlapping pathways can reflect the same genes. Within-pathway correlation can also overstate evidence in a preranked test. Interpret findings as hypotheses for NGP cells under this exposure.
