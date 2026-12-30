# Scientific and engineering decisions

The primary question was whether the relative response to HCI-2509 in NGP cells changed between 4 and 24 hours. This record follows the choices that shaped that comparison. Dates refer to the original analysis in December 2026.

## 23 December | Study selection and analysis plan

**Phases 0–1.** The computational budget assumed local execution under Ubuntu WSL2 in `~/projects/bulk-rnaseq/`. The initial budget allowed four task CPUs, 8–10 GiB of aggregate memory and a 30 GiB free-space reserve. No academic computing cluster was used.

The selection compared 13 studies, including 12 oncology studies and a technical fallback. The three highest scores were GSE104526 (88/100), GSE145482 (86/100) and GSE145171 (78/100). Published hit counts and significance did not enter the ranking.

[GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104526) and [ENA](https://www.ebi.ac.uk/ena/browser/view/PRJNA412925) described 16 single-end libraries for GSE104526. ENA listed 340,194,313 spots and 15,999,909,777 compressed bytes (14.90 GiB). The initial peak storage estimate was 49.90 GiB before the reserve.

**Phase 2.** The [statistical analysis plan](statistical-analysis-plan.md) was approved before expression data were inspected. Its original wording records the proposal as written. The primary endpoint was the treatment-by-time interaction. The two time-specific drug comparisons formed a separate secondary family. The plan specified Salmon, tximport, DESeq2 and Reactome enrichment with fgsea. Independence of the reported biological replicates and unrecorded batch effects remain sources of uncertainty.

## 23 December | Runtime verification

**Phase 3.** WSL, Docker and Git Bash were unavailable in the restricted Windows session, so a Git bundle transferred the first four commits to Ubuntu. Git used a repository-local noreply address. Base R 4.6.1 ran the design checks on Windows. The [Ubuntu smoke tests](phase3-runtime.md) used Nextflow DSL2, Nextflow 26.04.9, Java 21 LTS and Docker.

The initial run identified the Ubuntu image digest. The repeat pinned that digest and recorded `SMOKE_COPY` as submitted and then cached under `[a9/8c0e52]` in `.smoke/check.P0642crv`. GitHub matched the fifth commit, `1d96118e0d4b33b3c5a5a9ed24717b0c78c70995`. Renaming the then-private repository to `neuroblastoma-drug-response-rnaseq` changed the origin URL while preserving the original checkout name. The download checks subsequently verified the backing drive.

## 24 December | Read acquisition

**Phase 4.** The initial plan favored ENA's compressed FASTQs so each file could be verified against its published length and MD5. The downloader compared the 16-file manifest with the live report and supported sequential, resumable HTTPS transfers, gzip checks and atomic renaming. Metadata matched, but direct FASTQ transfers failed.

The [replacement route](acquisition.md) retrieved the same 16 accessions from NCBI SRA Open Data with a pinned SRA Toolkit 3.4.1 image. The batch recorded S3 object identities, validated each archive and scanned every regenerated FASTQ record. The S3 multipart ETag identifies the object. Separate SHA-256 values identify the archive and regenerated file. The ENA MD5 applies only to the ENA file.

The batch reused the successful pilot and excluded no runs. The [acquisition audit](phase4-acquisition.md) and [archived records](../metadata/acquisition/) account for 340,194,313 reads, 17,009,715,650 bases and 17,547,811,763 compressed bytes (16.34 GiB), within the 25 GiB cap. After verified temporary archives were removed, `du -sh` showed 17G of reads, 184K of scratch data and 24K of pilot files. The Windows drive had 83G free.

## 25 December | Library quality and sequencing lane

**Phase 5.** The [quality review](phase5-review.md) retained all 16 libraries without trimming or deduplication. SRR6127402 and SRR6127403 had the highest duplication estimates and received [additional scrutiny](phase7-review.md#follow-up-on-duplication) during quantification.

The [full-header counts](../metadata/qc/lane_counts.tsv) showed that each treatment and time combination had two libraries per lane. This met the [prespecified rule for a crossed block](statistical-analysis-plan.md#what-would-change-the-design). Before examining gene statistics, the analysis added lane to `~ time * drug`, giving `~ lane + time * drug`. The [model amendment](phase5-review.md#confirmed-sequencing-lanes-and-design-decision) preserved the primary contrast and testing families. The record was synchronized at `2774679`.

## 25–27 December | Reference selection

### 25 December · Transcript coverage and controls

**Phase 6.** The [GENCODE v50 checks](phase6-reference.md) at `a231948` agreed across Ubuntu and Windows on every reported metric and all three output SHA-256 values. The [Ubuntu report](../metadata/reference/primary_report.json) covers all 646,577 primary transcripts and 78,941 genes, including 20,131 protein-coding genes. Another 24,093 FASTA IDs fell outside the primary model set. The files occupied about 1.3 GiB in WSL.

The reference contained 1,663 sequence records beyond the first copy and 1,245 distinct sequences shared across gene IDs. Keeping duplicate transcript records preserved identifiers. A shared sequence alone cannot identify its gene of origin. Of the 38 transcripts under 31 bases, two came from protein-coding genes. The eventual seed length determined which targets required further scrutiny.

In the [index pilot](phase6-index-pilot.md) at `92bd89a`, Salmon rejected all 2,000 simulated genomic reads as decoys and mapped all 14,000 transcript reads. Both identical target IDs appeared in the output. MashMap 3 took 82.73 s and peaked at 3.80 GiB on chromosome 22 with only that chromosome's annotated transcripts. The [MashMap 2 test](phase6-decoy-shard.md) kept the same chromosome and expanded the queries to all eligible transcripts under an 8 GiB, four-CPU limit.

### 26 December · Search cost and simulated error

The MashMap 2 control passed at `c93a542`, but the full chromosome 22 search exceeded 20 minutes. Saving verified batches of whole transcripts preserved completed work across launches. The CPU, memory, search settings and 20-minute limit per launch stayed fixed. Cumulative runtime could exceed that limit.

The first saved batch alone took almost 17 minutes. The [exact overlap audit](phase6-decoy-shard.md) measured sequence sharing across pooled regions. It could not identify which original hits shared a continuous sequence. The remaining MashMap batches stayed paused. A [base-level alignment comparison](phase6-alignment-comparison.md) used the same first batch.

In the [paired simulation](phase6-decoy-validation.md), combining the two candidate sets reduced genomic misassignment. A [capacity test](phase6-capacity.md) with all transcript targets and these limited decoys reached the memory cap. The combined set therefore served as a benchmark while the [expanded chromosome 22 search](phase6-scale.md) tested a less costly approach.

The expanded search accounted for every duplicate. Extended minimap2 yielded fewer genomic errors than the strict filter at the same transcript retention. The combined pilot still prevented more genomic errors. Both filters were retained for comparison. The chromosome 1 run completed ten batches with 3.00 GiB peak mapper memory, supporting a wider search with the extended filter. The 102 transcripts too short for genomic discovery remained in the transcript target list.

### 27 December · Final index and sequence ambiguity

The [assembly-wide search](phase6-genome.md) yielded 90,834 intervals across 194 contigs. The [Salmon build](phase6-index.md) used these partial decoys, all primary transcript IDs, the verified image and k = 23. The 30 GiB storage reserve remained in place. The [index receipt](../metadata/reference/salmon_index.json) at `5c99726` accounts for every transcript ID and reconciles the 749 duplicate decoys.

The [final overlap audit](phase6-index.md#exact-matches-in-the-final-reference) at `c45b0be` verified all 12 installed files. All 1,688 genomic probes that mapped to transcripts had exact matches in the transcript reference. This check was separate from the chromosome 22 simulation. Neither experiment gives a mapping accuracy estimate for the study libraries.

## 27 December | Quantification and sample review

**Phase 7.** After reference verification at `2276a63`, the [single-library pilot](phase7-pilot.md) used SRR6127388, the acquisition and QC pilot. Library-specific insert measurements were unavailable. The prespecified single-end fragment distribution had a mean of 150 bp and an SD of 20 bp.

The [pilot record](../metadata/quantification/pilot.json) at `53ea962` supported [sequential quantification](phase7-batch.md). The batch reused the pilot. At pilot throughput, the deepest library was expected to take 19.2 minutes. Each new library had a 30-minute limit. Salmon inferred the format separately for each library. A call other than U would have stopped the batch for review. No mapping or expression threshold automatically excluded a sample.

The [primary review](phase7-review.md) at `4726c20` accounted for 340,194,313 reads across 16 unstranded libraries. The concentration of expression among abundant transcripts in the four treated 24 h libraries prompted further checks.

**Phase 8.** [Gene-level QC](phase8-gene-qc.md) compared blind PCA on the 500 most variable coding genes with PCA on all retained coding genes. The [sample review](phase8-review.md) at `1c15ae4` retained all 16 libraries, 17,845 expressed coding genes and the lane term before differential testing.

## 28 December | Differential expression

**Phase 9.** The [Reactome 98 mapping](../metadata/reactome/README.md) was fixed before gene testing. The analysis used the lane-adjusted design, a two-sided interaction test and a separate pooled correction for the secondary tests.

Each lane-by-time-by-treatment cell had two observations. DESeq2 requires at least three identical design rows for automatic Cook's screening. The analysis kept the native rule enabled, disabled count replacement and added an influence diagnostic across all 16 columns at the 99th percentile of F(5,11). The diagnostic changed neither P values nor testing families. Individual interactions with zero counts in both arms at either time were withheld from biological interpretation.

The [model review](phase9-review.md) retained all 16 libraries and identified 6,294 interaction discoveries. KLF5 warranted an omission check. Adjusted P values for independently filtered genes remained missing. Shrunken estimates served only for display and effect-size ranking.

## 28–29 December | Sensitivity to individual libraries and fragment length

**Phase 10.** The [sensitivity analysis](phase10-sensitivity.md) compared each refit with the original decisions and unshrunken effects. Informative estimates remained comparable even if filtering changed. An opposite sign required two nonzero effects with different signs. Effects unavailable because a whole time point had no counts were recorded separately.

The [timing trial](phase10-sensitivity.md#thread-comparison) found a small, variable speed benefit from eight threads at higher CPU cost. The two alternative runs retained four threads and an 8 GiB limit. Sequential processing and per-library checks allowed completed outputs to be reused.

The [fragment-length results](phase10-sensitivity.md#results-across-fragment-lengths) included three interaction sign reversals and changes in TP53 precision. KLF5 remained sensitive to a single observation. The 5,787 discoveries meeting the threshold in both alternatives with consistent direction describe overlap. The original 150 bp list, gene ranking and all 16 libraries remained the basis for further analysis.

## 29 December | Pathways and reporting

**Phase 11.** [Reactome enrichment](phase11-pathways.md) used the signed primary interaction Wald statistics for all 17,845 genes. The simulation settings and descriptive grouping rule were fixed before inspection of pathway P values. The analysis corrected all 1,403 tests together. The v98 hierarchy summarized overlap only after correction.

[Both focal sets](phase11-pathways.md#results) showed positive enrichment. They reflect themes from the original study. Grouping and reversing tied ranks were descriptive checks. Enrichment does not establish pathway activity or change the gene discovery list.

**Phase 12.** The [standalone Quarto report](phase12-report.md) supports local search and displays every matching Ensembl gene ID. It distinguishes filtered adjusted P values from effects withheld because a time point had no counts. A clean checkout supported the report check. The GitHub Actions workflow runs manually and does not publish releases.

## 30 December | Independent checks and release materials

**Phase 13.** Separate base R calculations and the original review exports checked the Phase 12 snapshot. The [audit](phase13-audit.md) preserved all discovery lists and clarified the limits of the MYCN comparison across assays. Independent calculations on the same data do not constitute external review or biological replication.

**Phase 14.** The overview and report present the treatment-by-time question and drug-to-control ratios at both harvests. Figure 23 uses archived estimates and pointwise intervals. The data, analysis plan and discovery lists remained unchanged. The [reproduction guide](reproduction.md) distinguishes offline verification from processing raw reads.

The [MIT license](../LICENSE) covers the original code. The release decision covered a draft only, with repository visibility unchanged at that point. The [README](../README.md) discloses AI assistance with implementation, editing and checks.
