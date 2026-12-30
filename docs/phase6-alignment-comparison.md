# Phase 6C | Chromosome 22 alignment comparison

This comparison measured the cost of obtaining transcript-to-genome alignments that could be checked base by base on the original laptop. The first MashMap 2 batch took 1,014.86 seconds. Its merged intervals support an [overlap audit](phase6-decoy-shard.md), but do not retain individual alignments.

This is a feasibility test. [Salmon's compact decoy method](https://salmon.readthedocs.io/en/stable/salmon.html#preparing-transcriptome-indices-mapping-based-mode) uses masked genomic sequence. The [SalmonTools reference implementation](https://github.com/COMBINE-lab/SalmonTools/blob/master/scripts/generateDecoyTranscriptome.sh) uses MashMap. Using minimap2 for candidate discovery is an experimental modification. A successful pilot alone cannot establish equivalence.

## Observed pilot on 26 December 2026

![On one paired batch minimap2 took 5.21 seconds and MashMap 2 took 1,014.86 seconds. Their candidate regions shared 11,979 bases.](figures/reference-benchmark.png)

The [minimap2 report](../metadata/reference/chr22_minimap2.json) at `ce4c1d5` and [MashMap 2 report](../metadata/reference/chr22_batch01.json) refer to the same batch. The synthetic control gave the same totals with both methods. Of 16,000 simulated reads, Salmon assigned 14,000 to transcript targets and classified 2,000 as decoys. This checks one known near-match and cannot measure sensitivity across all genomic contexts.

The elapsed times cover one mapper invocation each, including container startup. They exclude the download, reference verification, synthetic tests and postprocessing. The 194.8-fold time ratio applies only to this batch.

Minimap2 reported 746 alignments involving 325 distinct queries. After checks, 213 alignments from 130 queries passed. All 130 had a continuous 23-base match and 82 had a 50-base match within a passing alignment. The earlier pooled-sequence audit asked a different question and its counts cannot be compared directly to these.

The 49 merged minimap2 regions cover 43,459 bases. Of these, 11,979 bases (27.56%) intersect the original [6,722,754 bases of MashMap spans](../metadata/reference/chr22_overlap.json) before sequence filtering. In the reverse direction, those same bases represent 0.18% of the original spans. The region definitions differ. Neither set is a truth standard.

The two searches covered different regions. To compare their consequences for read assignment, the [paired simulation](phase6-decoy-validation.md) tested both methods on the same 50-base reads of known origin. It sampled regions unique to each set, shared regions, regions outside both sets and annotated transcripts. The analysis separated ambiguous templates and measured genomic misassignment and transcript retention separately. The combined set reduced genomic misassignment on this panel. The original MashMap search remained paused while a [capacity test](phase6-capacity.md) assessed a larger reference. This comparison used no study reads.

## Run in WSL

Use the verified Phase 6A reference, the original first checkpoint and Docker Desktop. From the repository root run

```bash
python3 tests/test_compare_chr22.py
python3 -u scripts/compare_chr22.py
```

The [container digest](../metadata/reference/minimap2.image) was resolved for [BioContainers 2.28--h577a1d6_4](https://quay.io/api/v1/repository/biocontainers/minimap2/tag/?specificTag=2.28--h577a1d6_4). Pull missing images only. Containers run sequentially with networking disabled. Each minimap2 invocation is limited to 4 CPUs, 8 GiB with no additional swap, 512 MiB per output file and 300 seconds. Verification, downloads, the synthetic Salmon control and parsing take additional time. No study reads are opened. Temporary alignment files are removed at exit. Keep the terminal report.

## Design and interpretation

1. Verify the saved checkpoint and the Phase 6A products. Repeat the synthetic control, including the near-match at 98% identity, unrelated queries, an identical transcript pair and Salmon decoy rejection. The synthetic substitution every 50 bases permits 23-base runs and precludes 50-base runs along that alignment.
2. Verify that both FASTA inputs have the same SHA-256 values as the first MashMap batch. Search the same 16,384 whole transcript sequences against the same masked chromosome 22. Measure the mapper separately from verification and alignment replay.
3. Use [minimap2](https://lh3.github.io/minimap2/minimap2.html) with the unspliced asm20 preset to find local sequence similarities. Request base-level alignments with `-c --eqx`, use 20 million query bases per mini-batch and allow up to ten secondary alignments per primary. The preset favors close matches. It does not guarantee discovery of every region at 80% identity.
4. Validate IDs, coordinates and strand. Exclude records spanning ambiguous bases, including masked exons. Replay all other alignment operations against the original sequences. Count a gap base as one alignment column. Require at least 500 bases on each side and at least 80% matching columns. Count distinct queries with uninterrupted 23- and 50-base matches **inside** these passing alignments. A 50-base match is informative but is not a requirement for a decoy.
5. Merge target intervals from passing alignments with at least one exact 23-base run and report their overlap with the original pooled spans. This describes the candidates only. Spans containing masked bases, divergent sequences, short homologies and repetitive regions may be underrepresented.

Compare wall time, memory, controls, counts and region coverage. The two mappers use different discovery and filtering rules. A faster search or smaller output alone cannot establish superior sensitivity or specificity. This test leaves both the stored checkpoint and the production index decision unchanged.
