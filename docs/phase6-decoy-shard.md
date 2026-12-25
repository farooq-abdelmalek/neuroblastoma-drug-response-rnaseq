# Phase 6C | First compact-decoy shard

The measured peak of MashMap 3 on chr22 was 3.80 GiB with only chromosome-local queries. The [Salmon 1.12 manual](https://salmon.readthedocs.io/en/stable/salmon.html#preparing-transcriptome-indices-mapping-based-mode) describes MashMap 2 as a compact decoy construction method. The [MashMap project](https://github.com/marbl/MashMap#MashMap3-important-changes) notes the higher sketch sampling rate and RAM use of version 3. Therefore test the original [MashMap 2.0](https://github.com/marbl/MashMap/tree/v2.0) method under a fixed CPU and memory envelope.

Run the new script in WSL with the verified GENCODE reference and Docker available.

```bash
python3 tests/test_decoy_shard.py
python3 scripts/decoy_shard.py
```

The digest-pinned MashMap 2.0 BioContainer uses no networking, four CPUs and at most 8 GiB of RAM, with no additional swap. Its map output is bounded by the shell file-size limit. Each mapping command has a 20-minute initial calibration budget and prints progress every minute. A timeout is a resource result and triggers review. It does not imply a failed biological reference. All steps run sequentially. The Windows backing volume must retain at least 30 GiB free with the existing 6 GiB working allowance. Do not start another heavy job concurrently.

First repeat the small synthetic search as a diagnostic, then run the positive control with an additional independent 65,536-base synthetic background contig (seed 2509). Both use 80% identity, segment length 500 and map filtering. The pinned Salmon 1.12.0 image, locale setup, seed length 23 and duplicate handling are unchanged. Require successful synthetic assignment before using the candidate on the human reference.

### Why the synthetic reference includes background

The original 8,113-byte reference at revision 13dc7bf returned no mappings with exit code zero. MashMap 2 [uses reference file size](https://github.com/marbl/MashMap/blob/v2.0/src/map/include/commonFunc.hpp) to [choose its sketch window](https://github.com/marbl/MashMap/blob/v2.0/src/map/include/map_stats.hpp). For this tiny input, the expected window is 500 k-mers. Each 500-base segment contains just 485 overlapping 16-mers. A window of 500 cannot fit. The retry records the actual settings for both input sizes to test this explanation. The unmodified small search is diagnostic only.

The four query sequences and the original 8,000-base positive target remain unchanged. The additional contig changes the reference size used for sketching. Only forward matches from `similar1` to `test_region` qualify, with at least 1,000 bases of contiguous span required. Any background or unrelated query hit stops the run. Background is excluded from the Salmon index. The original 16,000-read acceptance checks still apply. The software checks the effective window and the numbers of eligible and total queries before accepting results from the positive control or chr22.

### Chromosome 22

Then search all eligible primary transcripts against the exon-masked chr22. The complete compressed primary transcript FASTA is mounted read-only. MashMap ignores queries below its segment length. The complete expression target set remains intact, including short targets. This search includes transcripts on other chromosomes. No study FASTQ is opened.

The pinned [MashMap 2.0 code](https://github.com/marbl/MashMap/blob/v2.0/src/map/include/computeMap.hpp) outputs a ten-column format with zero-based inclusive target endpoints. Convert the target end to an exclusive end before taking sequences. Merge overlapping or adjacent spans using a coverage bitmap. Split those intervals at masked or ambiguous bases and retain contiguous ACGT regions at least as long as k=23. This prevents artificial junctions and random nucleotide substitution in the extracted decoys. Record each region's original coordinates and extract each separately. These are candidate decoys from only one chromosome. Independent chromosome searches can retain matches that a global best-mapping filter would discard, and the 500-base approximate search may miss short homologous genomic regions. Full-genome decoys would be more comprehensive.

The successful shard is stored in `../references/gencode_v50/compact_decoy_v2/chr22/` with `decoys.fa.gz`, `intervals.tsv` and `report.json`. Its source hashes, software recipe, synthetic assignments, memory and elapsed time are recorded. Reruns verify and reuse a completed shard. Work products from only the current temporary folder are removed after the run. Logs and failure reports remain under `../work/decoy_shard/`. Review the measured workload before scaling this approach to all reference contigs and building the final index. Do not quantify samples against this single-shard reference.
