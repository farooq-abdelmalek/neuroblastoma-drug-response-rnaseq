# Phase 6 | Full transcript indexing capacity

Before spending more time on genomic search, check whether Salmon 1.12.0 can build and open an index with all 646,577 primary targets and the **limited** combined chromosome 22 pilot decoys. This measures a near-baseline workload. It cannot establish whether a complete decoy set fits. The [Salmon manual](https://salmon.readthedocs.io/en/stable/salmon.html#preparing-transcriptome-indices-mapping-based-mode) describes the additional memory cost of full genome decoys.

From the WSL checkout, with the verified primary reference, first checkpoint and cached Docker images, run

```bash
python3 scripts/challenge_results.py
python3 tests/test_index_capacity.py
python3 -u scripts/index_capacity.py
```

The script checks the reference hashes, repeats only the first minimap2 batch, reconstructs the combined pilot FASTA and requires its SHA-256 to match the paired challenge. It then uses all primary transcripts with those same 10,326 pilot decoys. It requests that Salmon retain distinct transcript IDs when sequences are identical. Salmon uses k=23 as in the paired pilot.

The index is temporary. A small set of exact 50-base sequences from the first transcript batch tests loading and checks reported target IDs against the complete transcript-to-gene table. The report lists omitted targets and their lengths, capped at 50 examples. Any missing target of length at least 23 stops validation. Short omissions still need review before production. No study FASTQs are accessed and no expression results are published.

The preflight requires at least 46 GiB free on each volume. Containers run sequentially under four CPUs, 8 GiB per container and no extra swap. Minimap2 has a five-minute timeout. Salmon indexing and loading share a 20-minute timer after preparation. Every few seconds the script checks for at least 32 GiB free and less than 14 GiB of temporary files. These are monitored thresholds, so usage may briefly cross them. Docker state records memory kills separately from time and space stops.

The report in `../work/index_capacity/` records status, timing, observed memory, scratch and ID checks. The disposable container and temporary files are cleaned up on normal completion or handled failure. Review actual resource headroom before any expansion. The earlier reference and checkpoint remain intact.
