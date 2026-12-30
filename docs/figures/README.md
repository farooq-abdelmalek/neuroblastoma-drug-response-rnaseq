# Scientific figures

Run these commands from the repository root. The published PNGs are checked in, so viewing them requires no plotting software. Regeneration uses archived data only.

| Figure | Source | Build |
|---|---|---|
| [01 / Workflow](workflow.png) | [Design](../../metadata/GSE104526_design.tsv), [lane assignments](../../metadata/qc/lane_counts.tsv), [reference](../../metadata/reference/primary_report.json), [index](../../metadata/reference/salmon_index.json), [analysis plan](../statistical-analysis-plan.md) | `python3 scripts/plot_workflow.py` |
| [02 / Sequencing quality](lane-qc.png) | [FastQC metrics](../../metadata/qc/raw_metrics.tsv), design and lane assignments | `Rscript --vanilla scripts/plot_qc.R` |
| [03 / Synthetic control](decoy-control.png) | [Pilot sequences](../../scripts/index_pilot.py) and [observed totals](../../metadata/reference/pilot_result.json) | `python3 scripts/plot_decoy_control.py` |
| [04 / Reference benchmark](reference-benchmark.png) | [MashMap 2](../../metadata/reference/chr22_batch01.json), [pooled spans](../../metadata/reference/chr22_overlap.json), [minimap2](../../metadata/reference/chr22_minimap2.json) | `python3 scripts/plot_reference_benchmark.py` |
| [05 / Known-origin reads](decoy-validation.png) | [Paired read outcomes](../../metadata/reference/chr22_challenge.json) and the first batch reports | `python3 scripts/plot_decoy_validation.py` |
| [06 / Expanded search](decoy-screen.png) | [Screen](../../metadata/reference/chr22_scale.json) and [original controls](../../metadata/reference/chr22_challenge.json) | `python3 scripts/plot_scale.py` |
| [07 / Genomic candidates](genome-candidates.png) | [Assembled intervals and mapper metrics](../../metadata/reference/genome_candidates.json) | `python3 scripts/plot_genome.py` |
| [08 / Probe ambiguity](probe-overlap.png) | [Exact matches](../../metadata/reference/salmon_overlap.txt) and [build report](../../metadata/reference/salmon_index.json) | `python3 scripts/plot_overlap.py` |
| [09 / Quantification QC](quantification-qc.png) | [Primary results](../../metadata/quantification/primary.json), [raw QC](../../metadata/qc/raw_metrics.tsv), lane assignments and design | `python3 scripts/plot_quant.py` |
| [10 / Sample PCA](sample-pca.png) | [Blind PCA scores and variances](../../metadata/gene_qc/review.json) | `python3 scripts/plot_gene_qc.py` |
| [11 / Sample correlation](sample-correlation.png) | [Pearson matrix](../../metadata/gene_qc/review.json) | Same command as 10 |
| [12 / Gene composition](gene-composition.png) | [Sample summaries](../../metadata/gene_qc/review.json) | Same command as 10 |
| [13 / Time-specific effects](interaction-effects.png) | [Audited gene estimates](../../metadata/de/), [selection and interpretation](../phase9-review.md) | `python3 scripts/plot_de.py` |
| [14 / Mean abundance](de-ma.png) | Three Wald tables | Same command as 13 |
| [15 / Effect and evidence](de-volcano.png) | Three Wald tables | Same command as 13 |
| [16 / Dispersion and influence](de-diagnostics.png) | Diagnostics, normalized counts and design | Same command as 13 |
| [17 / Gene profiles](de-heatmap.png) | Normalized counts, interaction estimates, apeglm results and lanes | Same command as 13 |
| [18 / Library omissions](omission-stability.png) | [Omission statistics and retention counts](../../metadata/omission/) | `python3 scripts/plot_omission.py` |
| [19 / Fragment-length sensitivity](fragment-sensitivity.png) | [Paired refits and overlap](../../metadata/fragment_fit/), [primary estimates](../../metadata/de/) | `python3 scripts/plot_fragment_fit.py` |
| [20 / Reactome overview](pathway-overview.png) | [All eligible pathways](../../metadata/pathways/results.tsv) | `python3 scripts/plot_pathways.py` |
| [21 / Focal enrichment curves](pathway-curves.png) | [Interaction ranks](../../metadata/de/), [frozen sets](../../metadata/reactome/), [fgsea results](../../metadata/pathways/) | Same command as 20 |
| [22 / Shared leading edges](pathway-shared.png) | [Focal genes and time-specific estimates](../../metadata/pathways/focal.tsv) | Same command as 20 |
| [23 / Graphical abstract](graphical-abstract.png) | [Contrasts](../../metadata/de/), [sample map](../../metadata/quantification/primary_qc.tsv) | `python3 scripts/plot_abstract.py` |

Use Python with Pillow (tested with 13.0.0) for figures 01 and 03-23, and base R with grid (tested with 4.6.1) for figure 02. Use a Git checkout for the evidence checks. The Windows render uses Georgia Bold, Arial and Consolas. Python can fall back to Liberation or DejaVu fonts and R to system serif, sans and mono families. Font substitution can change spacing.

## Reading the analytical figures

| Figures | Encoding |
|---|---|
| 02, 09, 10, 12 | Petrol blue marks HCI-2509 and charcoal marks DMSO. Filled symbols indicate lane 1 and open symbols indicate lane 2. In the PCA, circles indicate 4 h and squares indicate 24 h. |
| 11 | A continuous pale-to-dark blue scale covers Pearson correlations from 0.970 to 0.996. Slashes mark the diagonal. |
| 13 | Open charcoal circles show the effect at 4 h and filled blue squares show the effect at 24 h. Read the interaction and its interval on the right. |
| 14, 15 | Among discoveries, blue indicates a negative estimate and terracotta a positive estimate. Gray marks adjusted p > 0.05. The interaction describes how the drug-to-control ratio changed. The other panels compare treatment with control at each time. |
| 16 | Terracotta rings flag genes above the Cook’s distance threshold. The asterisk marks the most influential KLF5 observation. |
| 17 | Blue and terracotta indicate lower and higher expression relative to the gene’s own mean on the log scale. Ivory marks zero. The scale saturates at ±2 standard deviations. |
| 18 | A terracotta square identifies the omission with the largest KLF5 shift. A charcoal line marks the full model. |
| 19 | Open blue circles represent 140 bp, filled charcoal circles 150 bp and terracotta squares 190 bp. Horizontal lines show pointwise 95% Wald intervals. The TP53 example was chosen after reviewing the results. |
| 20 | The four lowest adjusted P values in each direction are shown. Terracotta circles mark positive normalized scores and blue squares mark negative scores. Full labels are in the results table. |
| 21 | Each tick marks a ranked pathway member. Terracotta marks the leading edge up to the peak. The curves show raw running scores and the numbers on the left show normalized scores. |
| 22 | Blue circles show 4 h and terracotta squares 24 h. All 16 shared genes appear in decreasing order of the unshrunken interaction estimate. CDK2 is a post hoc illustration. |
| 23 | Open circles mark 4 h and blue squares mark 24 h. The linear axis shows ratios and pointwise 95% limits obtained by exponentiating log2 estimates and limits with base two. A ratio of one means equal estimated RNA abundance. These three genes illustrate different responses and were selected after analysis. |

## Conventions for future figures

- Start with a scientific question or measurement. State the denominator, units and whether data are observed, simulated or planned. Update the workflow labels when milestones change.
- Use a 2,160 px canvas width, 96 px margins, an asymmetric grid and thin divider rules. Keep the series name, section, accession and figure number in the running header.
- Use a classical bold serif for titles and key numbers, a sans serif for labels such as A / and B /, and tabular monospace figures for aligned measurements.
- Use alabaster `#F4F2ED`, charcoal `#1A1A1A` and neutral grays. Keep workflow diagrams monochrome and reserve forest sage `#2D6A4F` for the best performance value in a defined model comparison.
- Use petrol blue `#326681`, terracotta `#B85C43`, ivory `#FAF8F3` and neutral gray `#B8B8B2` for analytical plots. Give each color one meaning within a figure and label it explicitly. Use an 82 px maximum title size on dense figures.
- Use filled markers for lane 1 and open markers for lane 2. In Figure 10, circles indicate 4 h and squares indicate 24 h. Avoid relying on color to show significance, treatment or completion.
- Reuse [the Python layout](../../scripts/figure_style.py) or [the R template](../../scripts/plot_qc.R). Check the rendered result at README width and retain a reproducible script with each figure.
