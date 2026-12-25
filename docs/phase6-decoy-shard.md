# Phase 6C | First compact-decoy shard

The measured peak of MashMap 3 on chr22 was 3.80 GiB with only chromosome-local queries. The [Salmon 1.12 manual](https://salmon.readthedocs.io/en/stable/salmon.html#preparing-transcriptome-indices-mapping-based-mode) describes MashMap 2 as a compact decoy construction method. The [MashMap project](https://github.com/marbl/MashMap#MashMap3-important-changes) notes the higher sketch sampling rate and RAM use of version 3. Therefore test the original [MashMap 2.0](https://github.com/marbl/MashMap/tree/v2.0) method under a fixed CPU and memory envelope.

Run the new script in WSL with the verified GENCODE reference and Docker available.

```bash
python3 tests/test_decoy_shard.py
python3 scripts/decoy_shard.py
```

The digest-pinned MashMap 2.0 BioContainer uses no networking, four CPUs and at most 8 GiB of RAM, with no additional swap. Its map output is bounded by the shell file-size limit. Each mapping command has a 20-minute initial calibration budget and prints progress every minute. A timeout is a resource result and triggers review. It does not imply a failed biological reference. All steps run sequentially. The Windows backing volume must retain at least 30 GiB free with the existing 6 GiB working allowance. Do not start another heavy job concurrently.

First repeat the existing synthetic fixture with the candidate mapper (80% identity, segment length 500, map filtering). The already pinned Salmon 1.12.0 image, locale setup, seed length 23 and duplicate handling are unchanged. Require successful synthetic assignment before using the candidate on the human reference.

Then search all eligible primary transcripts against the exon-masked chr22. The complete compressed primary transcript FASTA is mounted read-only. MashMap ignores queries below its segment length. The complete expression target set remains intact, including short targets. This search includes transcripts on other chromosomes. No study FASTQ is opened.

The pinned [MashMap 2.0 code](https://github.com/marbl/MashMap/blob/v2.0/src/map/include/computeMap.hpp) outputs a ten-column format with zero-based inclusive target endpoints. Convert the target end to an exclusive end before taking sequences. Merge overlapping or adjacent spans using a coverage bitmap. Split those intervals at masked or ambiguous bases and retain contiguous ACGT regions at least as long as k=23. This prevents artificial junctions and random nucleotide substitution in the extracted decoys. Record each region's original coordinates and extract each separately. These are candidate decoys from only one chromosome. Independent chromosome searches can retain matches that a global best-mapping filter would discard, and the 500-base approximate search may miss short homologous genomic regions. Full-genome decoys would be more comprehensive.

The successful shard is stored in `../references/gencode_v50/compact_decoy_v2/chr22/` with `decoys.fa.gz`, `intervals.tsv` and `report.json`. Its source hashes, software recipe, synthetic assignments, memory and elapsed time are recorded. Reruns verify and reuse a completed shard. Work products from only the current temporary folder are removed after the run. Logs and failure reports remain under `../work/decoy_shard/`. Review the measured workload before scaling this approach to all reference contigs and building the final index. Do not quantify samples against this single-shard reference.
