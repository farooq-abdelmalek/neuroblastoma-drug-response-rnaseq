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
| [13 / Time-specific effects](interaction-effects.png) | [Audited gene estimates](../../metadata/de/), [selection and interpretation](../phase9-review.md) | `python3 scripts/plot_de.py`
| [14 / Mean abundance](de-ma.png) | Three Wald tables | Same command as 13 |
| [15 / Effect and evidence](de-volcano.png) | Three Wald tables | Same command as 13 |
| [16 / Dispersion and influence](de-diagnostics.png) | Diagnostics, normalized counts and design | Same command as 13 |
| [17 / Gene profiles](de-heatmap.png) | Normalized counts, interaction estimates, apeglm results and lanes | Same command as 13 |

Use Python with Pillow (tested with 13.0.0) for figures 01 and 03-17, and base R with grid (tested with 4.6.1) for figure 02. Figures 01 and 09-17 use the primary results and require a Git checkout. The Windows render uses Georgia Bold, Arial and Consolas. Python can fall back to Liberation or DejaVu fonts and R to system serif, sans and mono families. Font substitution can change spacing.

## Conventions for future figures

- Start with a scientific question or measurement. State the denominator, units and whether data are observed, simulated or planned. Update the workflow labels when milestones change.
- Use a 2,160 px canvas width, 96 px margins, an asymmetric grid and thin divider rules. Keep the series name, section, accession and figure number in the running header.
- Use a classical bold serif for titles and key numbers, a sans serif for labels such as A / and B /, and tabular monospace figures for aligned measurements.
- Use alabaster `#F4F2ED`, charcoal `#1A1A1A` and neutral grays. Reserve forest sage `#2D6A4F` for the winning performance value in a defined model comparison. Without a winner, stay monochrome. Preserve an explicit text label or shape distinction.
- Use filled markers for lane 1 and open markers for lane 2. In Figure 10, circles indicate 4 h and squares indicate 24 h. Avoid relying on color to show significance, treatment or completion.
- Reuse [the Python layout](../../scripts/figure_style.py) or [the R template](../../scripts/plot_qc.R). Check the rendered result at README width and retain a reproducible script with each figure.
