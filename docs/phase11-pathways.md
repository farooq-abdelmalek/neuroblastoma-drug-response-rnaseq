# Phase 11 · Exploratory Reactome enrichment

Do genes in a pathway tend to have more positive or more negative drug-by-time interactions than the rest of the ranked genes? The two focal pathways were named in [section 6 of the plan](statistical-analysis-plan.md) before the expression tests.

## Inputs and eligibility

The [input audit](../metadata/reactome/ranking.json) reconstructs the Phase 9 interaction table at the primary 150 bp assumption and checks the original archived evidence. All 17,845 protein-coding genes have finite signed Wald statistics and valid raw P values. Version removal yields 17,845 unambiguous human Ensembl gene IDs. The workflow stops on a collision or an invalid test.

- The ranking included all 3,806 genes excluded by independent filtering from gene-level multiple-testing correction. It used the unshrunken interaction statistic without a significance cutoff.
- The analysis sorted genes from largest to smallest statistic, breaking ties by ascending Ensembl ID. There are 877 genes in tied groups and 768 repeated nonzero values beyond the first in each group (4.30% of the ranking by the fgsea convention). Ties may affect the leading edge. The script checks the order in R before testing.
- The 7,548 genes without a Reactome assignment remained in the ranking. The other 10,297 genes match the [frozen human mapping](../metadata/reactome/README.md).
- The analysis flagged 978 genes with zero counts in both arms at one or both times. These genes met the ranking rule, but the absence of counts precludes individual biological interpretation of those interactions.

| Reactome v98 pathway | Mapped genes before intersection | Ranked genes |
|---|---:|---:|
| [Transcriptional Regulation by TP53](https://reactome.org/content/detail/R-HSA-3700989) | 424 | 356 |
| [G2/M Checkpoints](https://reactome.org/content/detail/R-HSA-69481) | 171 | 155 |

Of 2,843 pathways, 1,408 have fewer than 15 ranked genes and 32 have more than 500. Both focal sets qualify among the remaining **1,403 tests**. The [analysis plan](statistical-analysis-plan.md#one-exploratory-pathway-analysis) specified that both focal results would be reported regardless of significance.

## Run and audit

From the repository in Ubuntu with Docker Desktop running, use `bash scripts/pathways.sh`. The workflow rebuilds all inputs from tracked evidence. It requires no FASTQs, index or sample-level refits. It checks for 34 GiB free on the project and Windows volumes to preserve the 30 GiB reserve and allow for the image and workspace. One offline Nextflow task uses one CPU, at most 4 GiB RAM and a 30-minute task limit. The limit excludes image download and setup.

[fgseaMultilevel](https://bioconductor.org/packages/release/bioc/vignettes/fgsea/inst/doc/fgsea-tutorial.html) runs in the digest-pinned BioContainers image for fgsea 1.36.2 (build 1.36.2--r45ha27e39d_0). The signed standard score has weight 1. The seed is 104526 with one serial worker. Numerical settings fixed before testing are sampleSize 101, nPermSimple 10,000 and eps 0. The workflow recorded log2err and warnings to assess Monte Carlo uncertainty, especially near the decision boundary. Missing error estimates need individual review.

The analysis applied Benjamini–Hochberg correction once across all 1,403 pathways at 5% exploratory FDR. Python checks the full test family, every weighted running-sum score, ordered leading edge and adjusted P value. The normalized enrichment scores and null probabilities come from fgsea. The output under `../results/GSE104526/pathways/run.*/review.zip` includes the ranking and annotation flags, all set sizes, eligible memberships, full results, grouping links, software versions, trace and checksums.

## Interpretation

A positive score places pathway genes toward the end with larger increases in the drug-to-control ratio from 4 h to 24 h. A negative score places them toward larger decreases. A shift toward less repression can give a positive interaction. Neither sign establishes biochemical pathway activity. The leading edge contains the members contributing to the extreme of the running score.

After correction, the analysis linked significant pathways of the same sign if they shared a leading-edge gene and one was an ancestor of the other, or if their leading-edge Jaccard similarity (intersection divided by union) was at least 0.50. Connected components summarize overlap, including indirect links. Their identifier is the lexicographically first pathway ID. These descriptive groups leave all tests and adjusted values intact. Multiple overlapping pathways can reflect the same genes. Within-pathway correlation can also overstate evidence in a preranked test. Interpret findings as hypotheses for NGP cells under this exposure.

## Results

Both focal sets were enriched toward positive interactions in NGP cells. The HCI-2509 to DMSO expression ratio tended to rise from 4 h to 24 h among genes driving these signals. The estimates below use the original 150 bp quantifications and lane-adjusted model.

| Focal pathway | Ranked genes | Leading edge | Peak rank | ES | NES | Nominal P | BH-adjusted P | log2err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| G2/M Checkpoints | 155 | 88 | 4,260 | +0.535 | +2.069 | 2.24 × 10⁻⁹ | 5.17 × 10⁻⁸ | 0.775 |
| Transcriptional Regulation by TP53 | 356 | 114 | 2,789 | +0.357 | +1.507 | 4.28 × 10⁻⁵ | 3.43 × 10⁻⁴ | 0.557 |

ES is the largest deviation from zero in the weighted running score, with its sign retained. NES normalizes this score against the permutation null. An NES of +2.07 does not imply a doubling of expression. The log2err column estimates Monte Carlo uncertainty in the log2 P value. The difference between the two normalized scores has no separate significance test.

![Running enrichment scores and individual gene positions for the two focal pathways](figures/pathway-curves.png)

### Reading the genes behind the peaks

The two pathways have 53 ranked members in common. Their leading edges share 16 genes, including TP53, CDK1, CDK2 and CHEK2. Of the 186 distinct leading-edge genes, 116 have point estimates below control at 4 h and above control at 24 h, 52 above at both times and 18 below at both. These descriptions use signs alone. Selection on the interaction favors large changes and limits interpretation of these proportions.

CDK2 illustrates why the two time points matter. Its estimated treated-to-control ratio went from 0.71 at 4 h to 0.98 at 24 h. The interaction was +0.454 on the log2 scale (adjusted P = 0.000380). The 24 h comparison had adjusted P = 0.899. This pattern is consistent with an early decrease that had largely faded by 24 h. It does not show elevated expression at 24 h or establish equivalence to control. See [all focal genes](../metadata/pathways/focal.tsv) for unshrunken log2 effects and the separately adjusted interaction and time-specific tests.

![Time-specific drug effects for all 16 genes shared between the two leading edges](figures/pathway-shared.png)

### Broader patterns and limitations

Of the 1,403 tests, **415** met the exploratory 5% FDR threshold. There were 389 positive scores and 26 negative scores among those sets. Translation and protein localization had the lowest adjusted P values among positive sets. Rhodopsin-like receptors and keratan sulfate biosynthesis had the lowest among negative sets. These observations describe relative RNA patterns. They do not measure rates of protein synthesis or receptor signaling.

![Overview with the four lowest adjusted P values in each direction](figures/pathway-overview.png)

The [5,367 descriptive links](../metadata/pathways/links.tsv) connect the significant sets into 47 groups including singletons. One group contains 296 pathways. Both focal sets belong to that group through indirect links. Their leading edges share only 16 of 186 distinct genes (Jaccard 0.086). Neither is an ancestor of the other. The group label is an identifier with no biological priority. Counts of pathways or groups cannot be interpreted as counts of independent mechanisms.

[Gupta et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5839410/) examined p53 and G2/M signatures in the source experiment. Our analysis uses Reactome sets and directly ranks the change in treatment effect across time. This reanalysis shares samples with the published work. The results cannot independently replicate it, establish p53 protein activation or demonstrate cell-cycle arrest. Changes in cell populations could also contribute. [Correlation among genes](https://doi.org/10.1093/nar/gks461) can inflate apparent evidence. Fragment-length sensitivity was evaluated for gene effects only.

### Reproducibility checks

The [recorded run](../metadata/pathways/run.json) completed in a single Nextflow task (19.4 s) with fgsea 1.36.2 and R 4.5.2. All 1,403 pathways have finite uncertainty estimates. Sixteen adjusted P values fall between 0.045 and 0.055, so the exact count near the threshold may depend on Monte Carlo variation. Both focal adjusted P values are far below 0.05. No significant set has a leading-edge gene flagged for an empty time point.

The sole warning concerned tied ranks. A post hoc diagnostic reversed the order within each tie. Both focal raw scores agreed to 12 decimal places and both leading-edge memberships were unchanged. This check did not rerun permutations or replace the registered ranking.

Run `python3 scripts/review_enrichment.py` to rebuild inputs from the frozen evidence and check the [full table](../metadata/pathways/results.tsv), [overlap summary](../metadata/pathways/summary.json), [checksums](../metadata/pathways/audit.json) and focal genes. Pass `--export /path/to/review.zip` to compare with the original ZIP. The audit uses [archived fgsea output](../metadata/pathways/fgsea.tsv.xz) for the normalized scores and simulated probabilities. It recalculates observed scores, leading edges, BH values and grouping from the underlying tables. Run `python3 scripts/plot_pathways.py` to regenerate Figures 20–22.
