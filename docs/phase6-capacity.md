# Phase 6 | Full transcript indexing capacity

Salmon 1.12.0 built and opened a temporary index with all 646,577 primary targets and **only the combined chromosome 22 pilot decoys**. Peak memory reached the 8 GiB limit. With so few decoys, this test could not establish whether the full reference would fit. The [Salmon manual](https://salmon.readthedocs.io/en/stable/salmon.html#preparing-transcriptome-indices-mapping-based-mode) describes the additional memory cost of full genome decoys.

## Observed capacity, 26 December 2026

The [archived report](../metadata/reference/index_capacity.json) at `220bb8d` covers the complete primary transcript list and 10,326 pilot decoys from part of chromosome 22. Run `python3 scripts/check_capacity.py` for the offline audit.

| Measurement | Result |
|---|---:|
| Build time | 817.63 s |
| Build container peak | 8.00 GiB |
| Largest observed temporary footprint | 6.72 GiB |
| Temporary index | 1.29 GiB |
| Load and synthetic quantification | 7.63 s |
| Load container peak | 2.58 GiB |
| Synthetic sequences mapped | 16,327 of 16,384 |
| Reported target IDs | 646,577 of 646,577 |

Both Salmon calls returned zero and Docker recorded no OOM kill. The [cgroup peak](https://docs.kernel.org/admin-guide/cgroup-v2.html#memory) reached the configured limit. This includes cache and cannot establish how much additional sequence will fit. The 27 targets shorter than the 23-base seed still have output rows. Their IDs alone do not establish that reads can be assigned to them. The 57 unmapped probes are unclassified. They came from a different set of sequences and cannot be equated with the 27 short targets.

The temporary index was removed. Windows reported 79.74 GiB available before the run and approximately 69 GiB immediately afterward. Free space in the Linux filesystem can diverge from physical free space because [dynamic virtual disks can retain allocation](https://learn.microsoft.com/en-us/windows-server/administration/windows-commands/compact-vdisk). The logs cannot attribute the entire change to one file. Keep the 30 GiB host reserve.

## Reproduce only when needed

From the WSL checkout, with the verified primary reference, first checkpoint and cached Docker images, run

```bash
python3 scripts/challenge_results.py
python3 tests/test_index_capacity.py
python3 -u scripts/index_capacity.py
```

The script checks the reference hashes, repeats only the first minimap2 batch, reconstructs the combined pilot FASTA and requires its SHA-256 to match the paired challenge. It then uses all primary transcripts with those same 10,326 pilot decoys. It requests that Salmon retain distinct transcript IDs when sequences are identical. Salmon uses k=23 as in the paired pilot.

The index is temporary. A small set of exact 50-base sequences from the first transcript batch tests loading and checks reported target IDs against the complete transcript-to-gene table. The report lists omitted targets and their lengths, capped at 50 examples. Any missing target of length at least 23 stops validation. All IDs were present in this test. The [final index check](phase6-index.md#verified-build-27-december-2026) also accounted for the 27 targets shorter than the seed. Presence in the output does not establish that a read can map to a target. No study FASTQs are accessed and no expression results are published.

The preflight requires at least 46 GiB free on each volume. Containers run sequentially under four CPUs, 8 GiB per container and no extra swap. Minimap2 has a five-minute timeout. Salmon indexing and loading share a 20-minute timer after preparation. Every few seconds the script checks for at least 32 GiB free and less than 14 GiB of temporary files. These are monitored thresholds, so usage may briefly cross them. Docker state records memory kills separately from time and space stops.

The report in `../work/index_capacity/` records status, timing, observed memory, scratch and ID checks. The disposable container and temporary files are cleaned up on normal completion or handled failure. The [full build](phase6-index.md) has its own memory and scratch measurements. The earlier reference and checkpoint remain intact.
