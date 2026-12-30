# Phase 6 | Expanded chromosome 22 search

The first minimap2 search saw only 16,384 transcripts. On the [known-origin panel](phase6-decoy-validation.md), it missed many genomic sources captured by MashMap. Searching the remaining transcripts may reveal homologous regions cheaply. A second filter tests how much the previous 500-base minimum excluded. This remains an exploratory reference experiment.

## Design set before the screen

1. Recheck the [capacity evidence](phase6-capacity.md), original first-batch checkpoint, reference checksums and pinned images. Reproduce the original minimap2 comparison metrics and panel SHA-256.
2. Read every primary transcript in verified order. For discovery, skip only queries shorter than one 50-base study read and log the excluded count. The expression target list remains unchanged. Process at most 65,536 whole records per batch against the identical exon-masked chromosome 22. Save validated intervals and checksums outside Git in `../references/gencode_v50/compact_decoy_v2/mm2_chr22_v1/`.
3. Use the existing [minimap2 asm20 settings](https://lh3.github.io/minimap2/minimap2.html) and replay the same reported base alignments for both filters. Require at least 80% matching columns, an uninterrupted exact 23-base match and unambiguous sequence. Strict requires 500 aligned bases on each side. Extended accepts spans of at least 50 bases on each side. The latter is a postprocessing cutoff. The aligner's own seeding and scoring still limit short matches. Check that the extended regions contain all strict regions.
4. Merge coverage within each filter, then run three temporary Salmon references in sequence. Use the original first-batch union as a control and the two expanded candidate sets as comparisons. Keep all 16,384 original transcript targets, the same 65,536 reads and their original source labels fixed. Even if new intervals cover previously unselected regions, do not redefine the read groups. Require agreement with the original union's FASTA hash, summary totals and outcome counts for every stratum. The JSON stores paired outcomes in union, strict, extended order.
5. Examine genomic errors and transcript losses by group alongside retained decoy bases, CPU time and peak memory. A smaller output is useful only if it preserves performance. Any remaining discrepancy needs to be reported. Reusing these strata is a development check, not independent validation. No recipe is automatically promoted to production.

## Execution

In the existing WSL checkout use `python3 -u scripts/scale_chr22.py`. The process needs the two cached pilot images, 36 GiB free before launch and the stored first checkpoint. Containers run sequentially with no network or extra swap. Minimap2 has four CPUs and 4 GiB, and the temporary Salmon jobs have two CPUs and 4 GiB. Discovery has a 20-minute budget per launch and a 300-second timeout per mapper invocation. Initial verification, alignment parsing, first-batch replay and the final small Salmon comparisons add time. After a normal pause, the same command validates and reuses saved batches. A failed batch has no published result.

Reports are written to `../work/scale_chr22/`. Temporary query files, alignments and small Salmon indexes are discarded. No study FASTQs are accessed and the full transcript index is not rebuilt.

## Reconciliation after the first screen

The [first run](../metadata/reference/chr22_scale_stop.json) at `46143ce` completed all ten discovery batches (646,475 eligible transcripts). The union control returned 10,326 decoys. The strict arm returned 819 for 823 input intervals. The original one-to-one count check stopped the experiment before the extended arm. The report contains no duplicate assignments and cannot establish why four records were absent.

[Salmon 1.12.0 pins Pufferfish](https://github.com/COMBINE-lab/salmon/blob/v1.12.0/cmake/SalmonDependencies.cmake#L11-L16). Its [FASTA processing](https://github.com/COMBINE-lab/pufferfish/blob/5dce7f41a772aa3845095cd9a0539c5cd1cf5716/src/FixFasta.cpp#L247-L284) skips duplicate decoys even with `--keepDuplicates`. The [duplicate table and log](https://github.com/COMBINE-lab/pufferfish/blob/5dce7f41a772aa3845095cd9a0539c5cd1cf5716/src/FixFasta.cpp#L364-L387) allow an independent check before temporary files are removed.

Use `python3 -u scripts/scale_chr22.py --retry` with the original checkpoints. The small first-batch comparison is repeated to reconstruct the control. The ten expanded discovery batches must match the archived digests. A missing batch stops the retry. For a fresh run without checkpoints, omit `--retry`.

The FASTA remains unchanged. Each duplicate decoy must have exactly the same forward sequence as an earlier transcript or decoy. Check every such ID pair against `duplicate_clusters.tsv`, check the duplicate total in the log and require indexed plus verified duplicates to equal input intervals. A reverse complement alone cannot explain a loss. The report stores the evidence under `decoy_audit`. The two previously completed arms must reproduce their FASTA hashes and totals. No comparison is complete until all three arms and the paired outcomes pass.

## Completed comparison, 26 December 2026

The [retry](../metadata/reference/chr22_scale.json) at `9b4f513` recovered all ten batches. The original mapper calls took 123.51 seconds in total, excluding preparation and validation. Every missing interval was a verified duplicate of an earlier decoy in the same arm. Strict retained 819 of 823 intervals and extended retained 1,487 of 1,504. All 10,326 pilot union intervals were indexed.

![The pilot union had the fewest genomic errors. Both minimap2 sets lost two transcript controls.](figures/decoy-screen.png)

Run `python3 scripts/scale_results.py` to reconcile the 65,536 simulated reads per arm, including ambiguous templates. The figure excludes templates shared across source classes. Each source template contributes a clean read and a read with one substitution. The no-decoy baseline comes from the earlier experiment with the same panel and the same 16,384 transcript targets. The union control reproduced the original group counts.

| Reference | Genomic reads assigned to transcripts / 31,106 | Transcript reads lost / 32,650 |
|---|---:|---:|
| No decoys | 9,430 | 1 |
| Original pilot union | 331 | 6 |
| Strict minimap2 | 1,751 | 2 |
| Extended minimap2 | 1,532 | 2 |

Extended prevented 219 additional genomic errors relative to strict with unchanged transcript retention. Relative to the pilot union, extended produced 1,201 more errors on balance. Of this difference, 887 came from the original MashMap-only group. Sampling deliberately balanced groups defined by the original two methods. This favors coverage of the original regions. The panel measures neither study-wide error prevalence nor correct gene assignment. Both minimap2 filters operate on alignments already reported by [asm20](https://lh3.github.io/minimap2/minimap2.html). Lowering the length threshold cannot recover unreported matches.

## First large chromosome

At the end of the chromosome 22 screen, extended minimap2 was selected for a resource test on chromosome 1. The combined set remained the pilot benchmark. The first 16,384-query MashMap search alone took 1,014.86 seconds on chromosome 22, limiting its wider use. The [chromosome 1 run](phase6-genome.md#chromosome-1-result) and [assembly-wide search](phase6-genome.md) subsequently measured feasibility at larger scales. Neither provided independent validation of read assignments.

Run `python3 -u scripts/chr1_candidates.py` in Ubuntu. The [GRCh38.p14 chromosome 1 sequence](https://www.ncbi.nlm.nih.gov/grc/human/data) spans 248,956,422 bases. After input checks and exon masking, the same ten batches run sequentially with the pinned minimap2 image. The container ceiling is four CPUs and 6 GiB without extra swap. The 20-minute discovery budget excludes preparation. Each mapper call has a five-minute timeout. Keep at least 36 GiB free before launch. The runner checks space again before each new batch.

The two filters share a single search. Completed batch intervals stay under `../references/gencode_v50/compact_decoy_v2/mm2_chr1_v1/`. The report records merged sequence digests, time and memory. A normal pause is resumable. The measured resource use and candidate volume informed the search across the remaining contigs. This step uses no study reads and builds no index.
