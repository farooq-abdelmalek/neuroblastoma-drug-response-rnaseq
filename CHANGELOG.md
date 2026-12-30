# Changelog

## Unreleased

### Study findings

- **28 December 2026.** The [lane-adjusted DESeq2 analysis](docs/phase9-review.md) identified 6,294 of 17,845 genes with evidence that the relative response to HCI-2509 differed between 4 and 24 hours at 5% FDR. The analysis separated the interaction test, pooled time-specific tests and apeglm estimates for display. KLF5 showed sensitivity to one observation.
- **28–29 December.** The [sensitivity analysis](docs/phase10-sensitivity.md) reproduced the full model, omitted each library in turn and repeated quantification with fragment means of 140 and 190 bp. Of the 6,294 primary discoveries at 150 bp, 5,787 retained their direction and met the adjusted P threshold in both refits. The primary list stayed unchanged.
- **29 December.** The [exploratory Reactome analysis](docs/phase11-pathways.md) ranked all 17,845 genes by the signed interaction statistic. Of 1,403 pathways, 415 met the 5% FDR threshold. The archive includes the leading genes for both prespecified pathways and checks of enrichment scores and multiple-testing corrections.

### Data and analysis methods

- **23 December 2026.** The [statistical plan](docs/statistical-analysis-plan.md) defined the study design and hypotheses. Regression tests checked the design. The [WSL2 smoke test](docs/phase3-runtime.md) verified Nextflow execution and cache reuse with a digest-pinned Ubuntu image.
- **24 December.** ENA metadata matched the saved manifest, but the FASTQ download failed. The [SRA pilot](https://github.com/farooq-abdelmalek/neuroblastoma-drug-response-rnaseq/commit/3b1cc9fb57c36743b5095ba35e86c0340de9a451) established an alternative using NCBI SRA Toolkit 3.4.1. The [completed acquisition](https://github.com/farooq-abdelmalek/neuroblastoma-drug-response-rnaseq/commit/c1bf573f6fbad5f2febcab6089c09de20eb329bb) reused the pilot and verified all 16 FASTQs. The [audit record](docs/phase4-acquisition.md) includes archive identities and per-file checksums.
- **25 December.** The [quality review](docs/phase5-review.md) reconciled FastQC and MultiQC results, checked every read header and retained all 16 libraries without trimming. Both lanes contained all four groups. The model included lane under the prespecified blocking rule.
- **27 December.** A [single-library pilot](docs/phase7-pilot.md) checked library orientation and abundance estimates. The [serial Nextflow workflow](docs/phase7-review.md) verified all 16 Salmon outputs. Length-aware gene import and [sample quality checks](docs/phase8-review.md) retained the full cohort.
- **28 December.** The [Reactome 98 mapping](https://github.com/farooq-abdelmalek/neuroblastoma-drug-response-rnaseq/commit/cdedd4f524dbc5905dc8d3092c3f28fc4840c97a) was fixed before gene testing. [Four timing trials](https://github.com/farooq-abdelmalek/neuroblastoma-drug-response-rnaseq/commit/9b7609f715d977f94490387ee0c00aebf7a15a41) compared Salmon at four and eight threads. Per-library checkpoints allowed both alternative fragment-length runs to resume.

### Reference construction

- **25 December 2026.** Offline import resolved an EBI connection failure. The [GENCODE v50 checks](docs/phase6-reference.md) confirmed agreement on all three reference products and documented transcripts shared across gene IDs. A [container locale fix](https://github.com/farooq-abdelmalek/neuroblastoma-drug-response-rnaseq/commit/92bd89a4befca637fd62cf1d059873b7804ab823) allowed the Salmon 1.12.0 synthetic pilot to complete.
- **25–26 December.** The [first MashMap 2 control](https://github.com/farooq-abdelmalek/neuroblastoma-drug-response-rnaseq/commit/13dc7bf4eae69f2376cb219bf9c694e2736297f2) returned no matches because its sketch window exceeded the available k-mers. Adding synthetic background restored the expected match. The chromosome 22 search then reached its 20-minute limit. The [checkpointed retry](docs/phase6-decoy-shard.md) completed the first batch and allowed a comparison of runtime and sequence overlap with [minimap2](docs/phase6-alignment-comparison.md).
- **26 December.** A [four-way simulation](docs/phase6-decoy-validation.md) compared transcript-only, MashMap, minimap2 and combined references. After a [capacity test](docs/phase6-capacity.md), the [expanded chromosome 22 screen](docs/phase6-scale.md) reused ten saved batches and accounted for duplicate decoys. The chromosome 1 run used a 6 GiB container limit.
- **26–27 December.** The [genome search](docs/phase6-genome.md) covered all 194 primary contigs, reusing verified chromosome 1 and 22 searches. The [Salmon index audit](docs/phase6-index.md) checked file hashes, duplicate assignments and sequence ambiguity across 9,084 genomic probes.

### Reporting and verification

- **25–30 December 2026.** The [figure guide](docs/figures/README.md) documents the workflow diagram, controls, analytical color scales and graphical abstract. Ten quality and expression figures were revised without changing the estimates or tests.
- **29 December.** The [Quarto report](docs/phase12-report.md) added offline gene lookup. A [manual GitHub Actions workflow](.github/workflows/evidence.yml) checks the archived evidence.
- **30 December.** An [independent base R audit](docs/phase13-audit.md) checked gene, sensitivity and pathway results and clarified the limits of the MYCN comparison across assays. The [reproduction guide](docs/reproduction.md) distinguishes archived checks from reanalysis of raw reads. The [MIT license](LICENSE) covers the original project code.
