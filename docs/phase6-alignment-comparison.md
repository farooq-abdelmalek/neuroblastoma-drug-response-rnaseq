# Phase 6C | Chromosome 22 alignment comparison

Can we obtain checkable transcript-to-genome alignments at a practical cost on the laptop? The first MashMap 2 batch took 1,014.86 seconds. Its merged intervals support an [overlap audit](phase6-decoy-shard.md), but do not retain individual alignments.

This is a feasibility test. [Salmon's compact decoy method](https://salmon.readthedocs.io/en/stable/salmon.html#preparing-transcriptome-indices-mapping-based-mode) uses masked genomic sequence. The [SalmonTools reference implementation](https://github.com/COMBINE-lab/SalmonTools/blob/master/scripts/generateDecoyTranscriptome.sh) uses MashMap. Using minimap2 for candidate discovery is an experimental modification. A successful pilot alone cannot establish equivalence.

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
