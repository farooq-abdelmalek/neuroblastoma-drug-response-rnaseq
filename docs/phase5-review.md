# GSE104526 | Raw QC review, 25 December 2026

## Scope and reproducibility

The Ubuntu run used revision 26270a9, Nextflow 26.04.9, FastQC 0.12.1 and MultiQC 1.27.1. The pipeline verified all input hashes first. The review reconciled 16 individual FastQC ZIPs with MultiQC, the module flags, sample identities, 50 bp length, read totals, encoding, GC, duplication and recorded tool image digests. See [per-library metrics](../metadata/qc/raw_metrics.tsv). The external evidence export also contains a separate synthetic test. Its original encoding was inferred as Illumina 1.5, while all real files were called Sanger / Illumina 1.9. The revised synthetic fixture passed the independent Ubuntu smoke check with Phred+33 and both quality modules passing. Fontconfig reported an unwritable cache during this synthetic test. The FastQC ZIP was readable and its numerical checks passed.

To reproduce the table comparison, run `python3 scripts/review_qc.py /path/to/qc-evidence.zip`. Use --out with a new filename to export this study's metrics for comparison. The schema targets this study's 50-cycle layout and FastQC module set.

## Decisions before expression analysis

All 16 libraries entered quantification without trimming or deduplication. No library met the prespecified exclusion criteria. End quality and adapter content gave no reason to shorten these 50-base reads.

- All 340,194,313 reads were accounted for. GC was 49–51%. The lowest per-cycle median across all libraries was Q31. All final five medians were Q40 in every sample, with lower quartiles at least Q35. The maximum cycle-specific ambiguous base proportion was under 0.075%. The maximum cumulative match to any of the four tested adapter categories was 0.050404%. PolyA and PolyG were recorded separately. No overrepresented sequence flags appeared.
- The largest absolute A–T or G–C differences were 20.89–23.47 percentage points in cycles 1–12, peaking at cycle 2 or 8. The maximum fell below 4.5 points across cycles 13–50. This common early bias is consistent with priming effects. The mechanism cannot be established from QC alone.
- The complete header scan confirmed instrument HWI-ST1309R, run 166, flow cell C25ATACXX. In the eight lane 1 libraries, only one of 4,800 tile-cycle cells per library was more than 10 Phred units below its cycle average, always tile 2301 at cycle 19 (15.59–15.81 below). For lane 2, the largest deficit was at tile 2304, cycle 23 (7.89–8.03 below). Across all libraries 11–20 cells per library were more than 5 below. Tile-cycle proportions are not read fractions. Signal recurs at specific internal cycles, so universal end trimming would be poorly targeted. The run's version-specific [limits](https://github.com/s-andrews/FastQC/blob/v0.12.1/Configuration/limits.txt) set 5 and 10 as warning and failure thresholds.
- FastQC estimated duplication is 100 minus total deduplicated percentage. The descriptive means below give each library equal weight. They do not measure molecular duplication or establish causality.

| Group | Lane 1 (%) | Lane 2 (%) | Overall (%) |
|---|---:|---:|---:|
| DMSO 4 h | 42.26 | 44.70 | 43.48 |
| HCI-2509 4 h | 41.70 | 46.47 | 44.08 |
| DMSO 24 h | 42.88 | 46.41 | 44.65 |
| HCI-2509 24 h | 46.35 | 51.61 | 48.98 |

SRR6127402 and SRR6127403 crossed 50% (51.37% and 51.85%). The 24 h drug group exceeds its corresponding control in both lanes. Lane alone cannot account for this descriptive difference. Read depth, transcript abundance and technical complexity may contribute. Excluding these two libraries would have left only two treated 24 h samples, both from one lane. The primary model retained both libraries without adjusting for duplication percentage.

The [mapping review](phase7-review.md#follow-up-on-duplication) found similar concentration among abundant transcripts in the two treated 24 h libraries on the other lane. The [gene-level review](phase8-review.md) examined detection and sample distances. The [omission analysis](phase10-sensitivity.md#phase-10a-results) tested the influence of each library.

## Confirmed sequencing lanes and design decision

On 25 December 2026, the Ubuntu run of [the lane check](../scripts/check_lanes.py) verified the FASTQ hashes and scanned every header. All [340,194,313 headers](../metadata/qc/lane_counts.tsv) agree with the first-read assignments. Each run has exactly one lane. Lane 1 contains 176,584,677 reads and lane 2 contains 163,609,636. Each has eight libraries. The archived batch evidence ZIP SHA-256 is `da0307e2f1f5548f8bcc93330fb59ebb64dda62af690b6e320c7e9b376f7173e`. The lane scan and revised smoke check occurred after this ZIP was created.

To reproduce the scan from the Ubuntu checkout, choose a new output path and run `python3 scripts/check_lanes.py /path/to/lane_counts.tsv`. Compare it to the tracked lane table. Join on run accession and require one row per library.

The [original design](statistical-analysis-plan.md#what-would-change-the-design) used `~ time * drug`, with four columns. Each time-by-drug group had two libraries per lane. This met the prespecified rule for a technical block crossed with the study groups, so the primary design became `~ lane + time * drug` before expression testing. The fifth column estimates a common additive lane effect on the log scale. The interaction estimand, eligibility criteria and multiplicity plan stayed the same.

Replicate labels 1–2 and 3–4 coincide with the two lanes. The model cannot separate lane from processing differences shared by those sets. The labels do not establish biological pairing. The design decision used header information alone.

Using the complete lane counts matched to the design and QC metrics, `Rscript --vanilla tests/check_lane_design.R` gave rank 5/5, residual df 11, and full rank for every one-library omission. With lane 1, 4 h, DMSO as references and column order intercept, lane2, time24, drugHCI2509, time24:drugHCI2509, the primary contrast is (0,0,0,0,1). The 4 h and 24 h contrasts are (0,0,0,1,0) and (0,0,0,1,1). The [fitted model specification](phase9-differential.md#estimation-and-testing) gives the coefficient order for extracting these contrasts. See the [DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) on multifactor designs.

Sources: [Illumina identifiers](https://support.illumina.com/help/BaseSpace_Sequence_Hub_OLH_009008_2/Source/Informatics/BS/FileFormat_FASTQ-files_swBS.htm), [FastQC composition](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/3%20Analysis%20Modules/4%20Per%20Base%20Sequence%20Content.html), [FastQC duplication](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/3%20Analysis%20Modules/8%20Duplicate%20Sequences.html).
