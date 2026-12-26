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
