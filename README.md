# How the response to HCI-2509 changes over time in neuroblastoma cells

**Does a drug effect become stronger, fade or reverse between 4 and 24 hours?** This reanalysis of [GSE104526](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104526) compares HCI-2509 with a time-matched vehicle control in MYCN-amplified NGP cells. A direct test of the change in that ratio identified **6,294 protein-coding genes** at a 5% false discovery rate.

[Reproduce the results](docs/reproduction.md) · [Explore a gene offline](docs/phase12-report.md) · [Browse 23 figures](docs/figures/README.md) · [Read the audit](docs/phase13-audit.md)

![Of 17,845 genes, 14,039 passed filtering and 6,294 showed interactions. The MYCN ratio fell, CDKN1A moved toward control and TP53 rose above control.](docs/figures/graphical-abstract.png)

## Why test the interaction?

Of 5,710 genes significant only at 24 h, **1,471 lacked a significant interaction**, including 26 filtered from adjustment. Another 244 showed a significant interaction even though neither individual comparison reached significance. Comparing lists at the two harvests would miss both distinctions.

The [lane-adjusted model](docs/phase9-differential.md) estimates the log₂ drug-to-control ratio at 24 h minus the corresponding value at 4 h. Among the 6,294 discoveries, the ratio rose for 3,153 genes and fell for 3,141. The examples below illustrate why the sign needs context.

| Gene | 4 h ratio | 24 h ratio | Interaction, log₂ (95% CI) | Interpretation |
|---|---:|---:|---:|---|
| MYCN | 0.814 | 0.591 | −0.463 (−0.557, −0.368) | A larger decrease at 24 h |
| CDKN1A | 0.614 | 0.845 | +0.460 (+0.245, +0.675) | A smaller decrease at 24 h |
| TP53 | 0.980 | 1.444 | +0.559 (+0.409, +0.708) | Close to control at 4 h and higher at 24 h |

These examples were selected after analysis. Intervals are pointwise. [Gupta et al., Figure 8](https://pmc.ncbi.nlm.nih.gov/articles/PMC5839410/) reported no significant MYCN change by RT-PCR at 24 h and no decrease in MYCN protein in NGP cells at 48 h. The RNA-seq observation remains unconfirmed across assays.

[Full gene results](metadata/de/) · [Effect estimates and diagnostics](docs/phase9-review.md) · [Volcano plots](docs/figures/de-volcano.png) · [Heatmap](docs/figures/de-heatmap.png)

## How stable were the findings?

| Sensitivity check | Same direction | Significant in every refit |
|---|---:|---:|
| Omit each library once | 6,292 / 6,294 | 5,272 / 6,294 |
| Change assumed mean fragment length from 150 bp to 140 and 190 bp | 6,291 / 6,294 | 5,787 / 6,294 |

KLF5 illustrates the limits of counting stable signs. Omitting one 24 h control moved its interaction from −2.296 to −0.372. All 16 samples remain in the primary model. The [sensitivity analyses](docs/phase10-sensitivity.md) reuse those samples, so they cannot establish independent replication.

## Which pathways stood out?

We ranked all 17,845 genes by their signed interaction Wald statistic. Both prespecified Reactome sets concentrated toward positive interactions. G2/M checkpoints had a normalized enrichment score of +2.07 and transcriptional regulation by TP53 scored +1.51.

![Both prespecified sets peak near the positive end of the interaction ranking.](docs/figures/pathway-curves.png)

The [exploratory analysis](docs/phase11-pathways.md) identified 415 of 1,403 pathways at 5% FDR. Many share genes, including [16 shared leading-edge genes](docs/figures/pathway-shared.png) in the two focal sets. Relative RNA abundance in one cell line cannot establish checkpoint arrest, p53 activation, LSD1 mediation or patient benefit.

## From reads to results

[Gupta et al.](https://doi.org/10.18632/oncotarget.24035) exposed NGP cells to 3 µM HCI-2509 or DMSO. Each group had four reported biological replicates, split evenly across two lanes. The public records cannot establish whether all cultures had independent starts.

![Study design, reference and analysis stages from 16 libraries through pathway enrichment.](docs/figures/workflow.png)

Nextflow and Docker coordinated the analysis stages. [FastQC and MultiQC](docs/phase5-review.md) supported retaining all 16 libraries without trimming. [Salmon](docs/phase7-review.md) mapped 92.93% of 340,194,313 reads using GENCODE v50 and a [compact decoy index](docs/phase6-index.md). After [tximport and sample QC](docs/phase8-review.md), DESeq2 fitted `~ lane + time * drug`. The [analysis plan](docs/statistical-analysis-plan.md) defines the primary and secondary test families.

## Verify the evidence

From a full Git checkout with Python 3.12, run the first command to check archived results. The second builds the searchable HTML with Quarto 1.10.18.

```bash
python3 scripts/study_report.py --check
python3 scripts/study_report.py
```

Open `reports/GSE104526-report.html` locally. The [reproduction guide](docs/reproduction.md) covers the separate base R checks, figure generation and raw-data workflow. Some stages require original run receipts. The clean-checkout audit covered the archived results and report.

## Sources and credit

Analysis and visualization by Farouk Abdelmalek. The underlying experiment is from [Gupta et al. (2018)](https://doi.org/10.18632/oncotarget.24035), [GEO GSE104526](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104526) and [BioProject PRJNA412925](https://www.ebi.ac.uk/ena/browser/view/PRJNA412925). See [reference provenance](docs/phase6-reference.md) and [Reactome v98 attribution and transformations](metadata/reactome/README.md).

The [MIT license](LICENSE) covers the original project code. Third-party software, reference sequences, data and pathway annotations retain their own terms. AI tools assisted with implementation, editing and checks. The analysis decisions and validation record are documented in the [decision log](docs/decisions.md) and [audit](docs/phase13-audit.md).
