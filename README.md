# Time-dependent transcriptional response to HCI-2509 in NGP neuroblastoma

An incremental, reproducible bulk RNA-seq project using public data from [GSE104526](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104526).

**Explore the results offline.** The [Quarto report](docs/phase12-report.md) includes five figures and a gene lookup for all 17,845 ranked genes. Run `python3 scripts/study_report.py` with Quarto 1.10.18, then open `reports/GSE104526-report.html`. Use `--check` to verify the evidence without Quarto.

## Research question

Which protein-coding genes exhibit different drug-versus-vehicle expression ratios after 4 and 24 hours of exposure to HCI-2509 in MYCN-amplified NGP neuroblastoma cells?

The design includes 16 reported biological samples, four in each time-by-treatment group. The primary estimand is the log2 drug-by-time interaction. The approved [statistical analysis plan](docs/statistical-analysis-plan.md) defines the tests, sensitivity analyses and interpretation limits. Its crossed-block rule applies. The [Phase 5 review](docs/phase5-review.md) records the verified sequencing lanes and the fitted model `~ lane + time * drug`.

## Differential expression

The HCI-2509 to DMSO expression ratio changed between 4 and 24 hours for **6,294 genes** at a 5% false discovery rate. After adjustment for sequencing lane, the estimated ratio increased for 3,153 genes and decreased for 3,141. For example, RNA-seq placed MYCN at 81% of control at 4 h and 59% at 24 h.

The [scientific and technical audit](docs/phase13-audit.md) reproduced the discovery counts from archived estimates. The MYCN result is stable within this analysis. [Gupta et al., Figure 8](https://pmc.ncbi.nlm.nih.gov/articles/PMC5839410/) reported no significant MYCN change by RT-PCR at 24 h and no decrease in MYCN protein in NGP cells at 48 h.

![Six examples of time-specific effects and interaction estimates with pointwise confidence intervals.](docs/figures/interaction-effects.png)

Explore the [MA plots](docs/figures/de-ma.png), [volcano plots](docs/figures/de-volcano.png) and [gene expression heatmap](docs/figures/de-heatmap.png). The [figure guide](docs/figures/README.md) explains the scales, colors and commands for all 22 figures.

The [results review](docs/phase9-review.md) covers the 17,845 genes, multiple testing, influence checks and [full tables](metadata/de/). These estimates measure relative expression in NGP cells. The [Reactome mapping](metadata/reactome/README.md) was frozen before the [gene tests](docs/phase9-differential.md).

## Which pathways show a changing drug response?

Both prespecified Reactome sets were enriched toward positive interactions. For these genes, the HCI-2509 to DMSO expression ratio tended to rise between 4 h and 24 h. G2/M checkpoints had a normalized enrichment score of **+2.07** (adjusted P = 5.17 × 10⁻⁸) and transcriptional regulation by TP53 scored **+1.51** (adjusted P = 3.43 × 10⁻⁴). These RNA patterns alone cannot demonstrate checkpoint arrest or p53 activation.

![Running enrichment curves for G2/M checkpoints and transcriptional regulation by TP53. Both peak toward positive interactions.](docs/figures/pathway-curves.png)

The [exploratory analysis](docs/phase11-pathways.md#results) found 415 of 1,403 pathways at 5% FDR. Many pathways share genes. See the [overview](docs/figures/pathway-overview.png), [16 shared leading-edge genes](docs/figures/pathway-shared.png) and [full results](metadata/pathways/results.tsv).

## Sensitivity analysis

In [16 leave-one-out fits](docs/phase10-sensitivity.md), 6,292 of the 6,294 original interaction discoveries retained their sign in every fit. Only 5,272 met the adjusted P threshold in every fit. The magnitude of the KLF5 interaction depended strongly on one library. All libraries remain in the primary analysis.

![Interaction stability and KLF5 estimates after each library omission](docs/figures/omission-stability.png)

With assumed mean fragment lengths of 140 and 190 bp, **6,291 of the 6,294 primary interactions kept their direction in both refits**. Of these, 5,787 met the adjusted P threshold in both. The MYCN interaction changed very little. TP53 retained a positive interaction with a wider interval at 190 bp. These [sensitivity checks](docs/phase10-sensitivity.md#results-across-fragment-lengths) reuse the same 16 libraries. The 150 bp analysis remains primary.

![Fragment-length sensitivity of the primary discoveries and TP53 estimates at 140, 150 and 190 bp.](docs/figures/fragment-sensitivity.png)

## Study workflow

![Four groups of four libraries, each split evenly across two lanes. Quantification, gene-level QC, interaction tests, sensitivity checks and exploratory pathway analysis are complete.](docs/figures/workflow.png)

The [acquisition audit](docs/phase4-acquisition.md) covers 16 SRA-derived FASTQs (340,194,313 reads, 16.34 GiB). All local FASTQ hashes matched. [Raw read QC](docs/phase5-qc.md) retained all 16 libraries untrimmed. The [Salmon index](docs/phase6-index.md) passed its reference checks. The [pilot](docs/phase7-pilot.md) and [batch](docs/phase7-batch.md) quantified all 16 libraries.

## Primary quantification

Salmon mapped 92.93% of reads to transcripts. The top 100 transcripts in each library accounted for 18.82–19.96% of estimated counts in the four 24 h HCI-2509 libraries and 15.10–16.54% in the other 12. This pattern spans both sequencing lanes. The [quantification review](docs/phase7-review.md) explains why all samples were retained for gene-level QC.

![Per-library mapping, decoy and forward orientation percentages alongside raw duplication and transcript concentration.](docs/figures/quantification-qc.png)

## Gene-level sample QC

The [gene-level workflow](docs/phase8-gene-qc.md) retained 17,845 protein-coding genes with positive counts in at least one library. All 16 libraries remain in the analysis. The treated libraries separate by time in PCA, while controls overlap.

![PCA of 16 libraries with time, treatment and lane indicated.](docs/figures/sample-pca.png)

The [sample review](docs/phase8-review.md) examines [replicate correlations](docs/figures/sample-correlation.png), [expression concentration](docs/figures/gene-composition.png) and the evidence for retaining the lane adjustment.

## What the raw reads show

![QC of all 16 libraries. Each group includes two libraries on each lane. Tile quality deficits are larger on lane 1, while two treated 24-hour libraries on lane 2 exceed 50% estimated duplication.](docs/figures/lane-qc.png)

Each group spans both sequencing lanes, allowing an additive lane adjustment. The [quantification review](docs/phase7-review.md) retained both 24 h libraries with high duplication. Rebuild the figure with `Rscript --vanilla scripts/plot_qc.R` from the [QC metrics](metadata/qc/raw_metrics.tsv) and [verified lane counts](metadata/qc/lane_counts.tsv).

## How we check the reference

The [GENCODE v50 preparation](docs/phase6-reference.md) passed on Ubuntu and Windows. The [reference report](metadata/reference/primary_report.json) covers 646,577 primary transcripts. The [synthetic indexing pilot](docs/phase6-index-pilot.md) tested whether a read with a better genomic match could inflate a similar transcript's estimated expression.

![In a synthetic test, a genomic read matches the decoy at 50 of 50 bases and the transcript at 49. Salmon classified 2,000 of 16,000 simulated reads as decoys.](docs/figures/decoy-control.png)

The [chromosome 22 comparison](docs/phase6-alignment-comparison.md) found a large runtime difference and limited overlap between sets of candidate regions. The [paired simulation](docs/phase6-decoy-validation.md) found that each method prevented errors the other missed. The [capacity test](docs/phase6-capacity.md) returned all transcript IDs with a limited decoy set and reached the 8 GiB container limit. See the [timing figure](docs/figures/reference-benchmark.png), [validation figure](docs/figures/decoy-validation.png) and [figure guide](docs/figures/README.md).

The [expanded screen](docs/phase6-scale.md) found 219 fewer genomic misassignments with the extended minimap2 filter than with the strict filter. The combined pilot still prevented more errors on this selected simulation panel. [Figure 06](docs/figures/decoy-screen.png) compares genomic errors and transcript retention.

The [genome search](docs/phase6-genome.md) screened 194 contigs and found 90,834 candidate intervals spanning 103.17 million bases. [Figure 07](docs/figures/genome-candidates.png) shows their distribution and mapper memory. Salmon retained 90,085 decoys after 749 exact duplicates were reconciled. The synthetic load test returned all 646,577 transcript IDs. Run `python3 scripts/audit_index.py` to verify the [build report](metadata/reference/salmon_index.json) without the large reference files.

All 1,688 genomic probes that mapped to a transcript also had an exact 50-base match somewhere in the transcript reference. [Figure 08](docs/figures/probe-overlap.png) shows how the remaining probes were classified. This selected simulation cannot estimate the error rate in the study libraries.

## Verify the design

From the repository root, using R 4.6.1 (base R only):

```bash
Rscript --vanilla tests/check_design.R metadata/GSE104526_design.tsv
Rscript --vanilla tests/check_lane_design.R
```

This checks accession identity, design rank, contrast directions, and rejection of invalid metadata. The synthetic examples are not expression measurements.

## Run the infrastructure smoke test

Follow [environment and migration instructions](docs/environment.md). The smoke workflow only copies a synthetic text fixture using a container; it tests file staging and execution, not RNA-seq. The smoke workflow has been verified. See the [QC instructions](docs/phase5-qc.md) for the separate FastQC and MultiQC workflow.

## Files

- `metadata/` contains study records, checksums, analysis tables and run receipts.
- `docs/` contains the analysis plan, methods, decisions and figure guide.
- `report/` contains the Quarto template, styles and searchable results interface.
- `tests/` contains design checks, regression tests and synthetic controls.
- The root Nextflow workflows and `modules/` cover the smoke test through pathway analysis.
- `scripts/` contains run wrappers, analysis code, audits and figure generators.

Sequencing inputs, references, work caches and generated outputs live outside the tracked repository. Code licensing will be selected before public release.

## Sources

- [GEO GSE104526](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104526)
- [Gupta et al., Oncotarget (2018)](https://doi.org/10.18632/oncotarget.24035)
- [ENA PRJNA412925](https://www.ebi.ac.uk/ena/browser/view/PRJNA412925)
