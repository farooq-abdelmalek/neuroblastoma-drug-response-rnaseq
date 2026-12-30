# Scientific and engineering decisions

## Phase 0 — approved

Local execution is preferred. Budget 4 task CPUs and 8–10 GiB aggregate memory, preserve at least 30 GiB free disk space. The permanent execution location is planned on an Ubuntu WSL2 Linux filesystem under ~/projects/bulk-rnaseq/, subject to verification of backing drive and permissions. Do not use academic HPC without authorization.

## Phase 1 — approved

GSE104526 was selected after comparison of 13 studies (12 oncology studies and a technical fallback). The three highest-ranked studies were GSE104526 (88/100), GSE145482 (86/100), GSE145171 (78/100). No published hit counts or significance drove selection. GSE104526 consists of 16 single-end libraries, 340,194,313 archived spots and 15,999,909,777 compressed bytes (~14.90 GiB). The provisional peak disk estimate is ~49.90 GiB. See [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104526) and [ENA](https://www.ebi.ac.uk/ena/browser/view/PRJNA412925).

## Phase 2 — approved

The approved plan is preserved verbatim as a historical prespecification in statistical-analysis-plan.md. Its original proposed-status wording reflects its creation date; approval was subsequently granted by the project owner. The treatment-by-time interaction is the primary endpoint, with separate time-specific comparisons secondary. The independence of reported biological replicates and unknown batch structure remain limitations. Use Salmon, tximport, DESeq2 and Reactome/fgsea in later phases; exact tool images and reference checksums will be resolved before use. No expression data have been inspected.

## Phase 3 - approved and completed

Keep the first commits in a local staging repository because WSL access and Docker daemon access failed in the restricted Windows session. Git Bash also failed to create an MSYS runtime object. This is not proof that the user's interactive Ubuntu session is broken. Preserve history through a Git bundle and migrate into Linux after the runtime is checked. Configured Git identity is repository-local, using the account-derived GitHub noreply address; confirm attribution on GitHub before pushing. No external repository has been created and no push authorized.

Use Nextflow DSL2 and Docker. Target Nextflow 26.04.9 and Java 21 LTS. The owner retrieved the dated Ubuntu image, verified its digest, and passed the initial workflow and cached rerun. The configuration now pins that digest; the revised harness requires a final Ubuntu rerun. See phase3-runtime.md. Base R 4.6.1 supports the existing design checks; the biology toolchain remains deliberately uninstalled until its corresponding phases. The code license awaits an owner decision.

The owner confirmed the post-pin smoke rerun passed, with submitted and cached SMOKE_COPY task [a9/8c0e52] and evidence .smoke/check.P0642crv. Five commits were pushed; HEAD 1d96118e0d4b33b3c5a5a9ed24717b0c78c70995 was verified on GitHub. The owner authorized renaming the private repository to neuroblastoma-drug-response-rnaseq. The permanent local directory retains its original name; the origin URL was updated and worktree remained clean. Physical backing-volume confirmation carries forward as the mandatory Phase 4 download preflight.

## Phase 4 - approved and completed

Use the ENA generated compressed FASTQs rather than regenerating from SRA, to preserve the published lengths and checksums. Compare the frozen 16-file manifest to the live ENA file report before transfer. Use sequential resumable HTTPS downloads, independent length/MD5/gzip validation, and atomic promotion of verified partial files. No biological samples or runs may be excluded without review. Actual FASTQ record counts, length distributions and sequence quality belong to Phase 5.

Superseding implementation decision (24 December 2026): direct ENA data transfers failed despite matching live metadata. Use the same 16 accessions from the NCBI public SRA Open Data archive, pinned NCBI SRA Toolkit 3.4.1, and archive validation plus complete FASTQ record validation. Freeze S3 object identities and record archive and FASTQ SHA-256 (multipart ETag is not a file MD5; regenerated FASTQs need not match ENA byte hashes). The pilot was successful and reused. All 16 were subsequently validated, 340,194,313 reads, 17,009,715,650 bases, 17,547,811,763 compressed bytes (16.34 GiB). No run excluded. The owner executed explicit temporary-archive cleanup; observed raw data 17G (`du -sh`), scratch 184K and pilot 24K, 83G free on the Windows backing volume. The 25 GiB retained-data cap was met. Record-level validation is distinct from Phase 5 analytical quality assessment. See phase4-acquisition.md and metadata/acquisition/ for evidence.

## Phase 5 - approved, 25 December 2026

Retain all 16 single-end libraries untrimmed, without deduplication. Revisit SRR6127402 and SRR6127403 during mapping and expression diagnostics. The [full-header lane counts](../metadata/qc/lane_counts.tsv) establish two lanes crossed with treatment and time. Apply the predeclared rule for crossed blocks using `~ lane + time * drug`. See [the dated review](phase5-review.md) for contrast order, limitations and the completed smoke rerun. No gene statistics were inspected. GitHub synchronization at 2774679 was confirmed by the owner.

## Phase 6 - approved and completed, 27 December 2026

Start with a [release-specific reference check](phase6-reference.md). Review primary transcript coverage, identical sequences, short records and storage use before fixing the compact decoy recipe. Preserve all original read files.

On 25 December 2026 the Ubuntu build at a231948 matched the Windows verification on every metric and all three output SHA-256 values. The [Ubuntu report](../metadata/reference/primary_report.json) covers 646,577 primary transcripts and 78,941 genes, including 20,131 protein-coding genes. The complete transcript FASTA supplied 24,093 additional IDs outside the primary model set. All primary IDs matched. The reference occupies about 1.3 GiB in WSL.

There are 1,663 sequence records beyond the first copy and 1,245 distinct sequences shared across gene IDs. Keeping duplicate transcript records preserves identifiers. Shared sequence alone cannot identify the originating gene. Flag this ambiguity during interpretation. The 38 transcripts under 31 bases include two from protein-coding genes. Reconcile short targets to the actual index and quantification outputs before gene-level import. The next step is a bounded [index pilot](phase6-index-pilot.md).

Phase 6B pilot passed in WSL at 92bd89a on 25 December 2026. All 2,000 simulated genomic reads were correctly rejected as decoys and all 14,000 transcript reads were mapped, with both identical target IDs represented. The chr22 MashMap 3 search peaked at 3.80 GiB in 82.73 s. This result is for one chromosome and only its annotated transcripts. Test the original MashMap 2 decoy method against all eligible verified transcripts on chr22 under the approved 8 GiB and four CPU budget. Preserve a completed shard for possible use in the full reference. See [Phase 6C](phase6-decoy-shard.md).

On 26 December 2026 the MashMap 2 control passed but the all-query chr22 search exceeded 20 minutes at c93a542. Keep the CPU, RAM, search settings and per-launch chromosome search budget. Save validated batches of whole transcripts so the next launch can reuse completed work. Cumulative runtime may exceed 20 minutes. Evaluate this chromosome before authorizing any expansion to other contigs.

The first saved batch took almost 17 minutes. The [exact overlap audit](phase6-decoy-shard.md) measures sequence sharing across pooled regions. It cannot resolve which original hits share a continuous sequence. Leave the remaining batches paused and compare [base-level alignment](phase6-alignment-comparison.md) on the same first batch. No change to the final index recipe or statistical plan has been adopted.

On 26 December the [paired simulation](phase6-decoy-validation.md) favored combined candidates for reducing genomic misassignment. The [capacity run](phase6-capacity.md) succeeded with these limited decoys and hit the memory cap. Keep the union as a benchmark, preserve the original checkpoint, and test [broader discovery on chr22](phase6-scale.md) under a smaller memory limit. No change to the final recipe or the approved analysis plan follows from this pilot alone.

The [expanded search](phase6-scale.md) accounted for every duplicate. Extended minimap2 reduced genomic errors relative to strict with the same transcript retention. The pilot union still prevented more genomic errors. Carry extended forward for a bounded chromosome 1 resource check, preserving both interval sets and the earlier benchmark. No final reference selection, study quantification or change to the statistical model.

Chromosome 1 completed all ten batches with 3.00 GiB peak mapper memory. Assemble [extended candidate sequences](phase6-genome.md) under the same per-container limits before deciding how to index. Preserve separate pilot controls and the 30 GiB storage reserve. The 102 short transcripts excluded from genomic search remain in the transcript target list.

On 27 December 2026 the full search returned 90,834 intervals across the 194-contig assembly. Use this compact reference for a [bounded index build](phase6-index.md) at k = 23 with all primary IDs and the verified Salmon image. Keep the pilot comparison as a limitation. Require reconciliation of duplicate decoys and synthetic outcomes before considering study quantification.

Freeze the verified [index receipt](../metadata/reference/salmon_index.json) from 5c99726 for subsequent checks. The index returned every transcript ID and all duplicate decoys were reconciled. Assess exact sequence sharing for the selected genomic probes separately from the chromosome 22 pilot. No study quantification or phase transition is authorized by the build result alone.

The [final overlap audit](phase6-index.md#exact-matches-in-the-final-reference) at `c45b0be` verified the 12 installed files. All 1,688 genomic probes mapped to transcripts had exact matches in the transcript reference. Keep the verified index for a proposed single-library pilot. The synthetic controls cannot predict mapping accuracy in study samples. Await explicit Phase 7 approval before quantifying any library.

## Phase 7 - primary quantification approved

The owner confirmed GitHub main at `2276a63` and approved Phase 6. Begin the [quantification pilot](phase7-pilot.md) with SRR6127388, the same library used to test acquisition and raw QC. Review resource use, mapping, compatibility and inferred strand before scaling. Use the prespecified single-end fragment prior. No library-specific insert measurements have been supplied.

The [pilot evidence](../metadata/quantification/pilot.json) at `53ea962` supports proceeding with [serial primary quantification](phase7-batch.md). Reuse the verified pilot. Preserve automatic inference per sample and pause for review if any format differs from U. The deepest library would need about 19.2 minutes if time scaled with reads. Allow up to 30 minutes per new library with the same CPU, memory and storage protections. No threshold on mapping or expression is used for automatic exclusion.

The [primary review](phase7-review.md) reconciled all 340,194,313 reads. Keep all 16 unstranded libraries, the original lane adjustment and the prespecified sensitivity checks. Inspect the expression concentration of the four treated 24 h libraries during gene-level QC.

## Phase 8 - gene-level import and sample QC

On 27 December 2026 the owner approved Phase 7 at `4726c20` and authorized [Phase 8](phase8-gene-qc.md). Compare blind PCA on the 500 most variable coding genes with PCA on all retained coding genes. Resolve sample-level QC before testing treatment effects.

The [sample review](phase8-review.md) retains all libraries, 17,845 expressed coding genes and the lane term. Track the 24 h treated group’s concentration during model diagnostics. Await Phase 8 approval before differential testing.

## Phase 9 - differential expression

On 28 December 2026 the owner approved Phase 8 at `1c15ae4` and authorized Phase 9. Freeze [Reactome 98](../metadata/reactome/README.md) before gene testing. Retain the registered two-sided interaction, separate pooled secondary family and lane-adjusted design.

Each lane-by-time-by-treatment cell has two observations. DESeq2 requires at least three identical design rows for automatic Cook's screening. Leave the native rule enabled, disable count replacement and report an additional diagnostic across all 16 columns at the conventional 99th percentile of F(5,11). This flag changes neither p-values nor membership of the testing families. Preserve the planned one-library omissions. Withhold biological interpretation of any interaction with both arms zero at either time.

Retain all 16 libraries and the original 6,294 interaction discoveries after the [Phase 9 review](phase9-review.md). Flag KLF5 for the planned omission analysis. Keep filtered decisions missing and use the shrunken effects only for display and ranking. Sensitivity and pathway analyses remain pending.

## Phase 10 | Sensitivity analysis

Freeze the original Phase 9 decisions and unshrunken effects. Compare shared informative estimates even if independent filtering changes. Report an opposite sign only for two nonzero effects with different signs. Record an unavailable estimate separately when a whole time point has no counts. The [sensitivity protocol](phase10-sensitivity.md) documents the two checks and the limits of interpretation.

Keep the four threads and 8 GiB limit used in Phase 7. The [timing trial](phase10-sensitivity.md#thread-comparison) found a small, variable speed benefit from eight threads at higher CPU cost. Requantify sequentially under both planned means. Each completed library is checked separately and can be reused on restart.

The [completed sensitivity checks](phase10-sensitivity.md#results-across-fragment-lengths) leave the 150 bp list and all 16 libraries in place. Report the three interaction sign reversals and the dependence of TP53 precision on fragment length. Keep KLF5 flagged for influence. The 5,787 discoveries meeting the threshold in both alternatives are a descriptive overlap. Maintain the registered primary ranking for any subsequent pathway analysis.

## Phase 11

Use the signed primary interaction Wald statistics for [Reactome enrichment](phase11-pathways.md). All 17,845 genes qualify. Test 1,403 pathways in one family. Fix the simulation settings and descriptive grouping rule before viewing pathway P values. Use the v98 hierarchy only to summarize overlap after correction.

Retain the complete [Phase 11 results](phase11-pathways.md#results). Both focal sets show positive enrichment. Grouping and reversing tied ranks are descriptive checks. No pathway result changes the primary gene list or establishes pathway activity. The two focal sets reflect themes from the original study.

## Phase 12

Build a [standalone Quarto report](phase12-report.md) from the approved snapshot. Keep the search local and display every matching Ensembl gene ID. Distinguish filtered adjusted values from effects withheld for empty time points. Check the report in a clean checkout before independent review. Keep GitHub Actions manual and publication separate.

## Phase 13

Audit the approved Phase 12 snapshot with separate base R calculations and the original review exports. Retain all discovery lists. Explain the limits of cross-assay evidence for MYCN in the report and overview. The [audit](phase13-audit.md) distinguishes internal checks from external review and raw-data reproduction.

## Phase 14

Lead with the treatment-by-time question and show ratios at both harvests. Figure 23 uses the archived estimates and pointwise intervals. Preserve the Phase 13 data, analysis plan and discovery lists. The [reproduction guide](reproduction.md) separates offline verification from processing raw reads. The owner selected MIT for original code and authorized a draft release with repository visibility unchanged.
