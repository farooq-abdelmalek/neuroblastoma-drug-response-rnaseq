# Phase 6B | Decoy and indexing pilot

The [Phase 6A report](../metadata/reference/primary_report.json) records the verified reference. The three output hashes and every reported metric agreed across Windows and Ubuntu. This pilot uses no study reads. It tests a candidate recipe before any full index build.

Run in Ubuntu with Docker Desktop running. The pilot requires 36 GiB free on the Windows backing volume and the Ubuntu filesystem. It pulls [two digest-pinned images](../metadata/reference/pilot_images.json) when missing. Each tool runs alone with networking disabled, at most two CPUs, a 4 GiB memory limit and no additional swap. Temporary data stay under the sibling work directory. On success, inspect `../work/index_pilot/pilot.json` for the revision, versions, commands, synthetic results, chromosome statistics, elapsed seconds and cgroup peak bytes where available.

```bash
python3 tests/test_index_pilot.py
python3 scripts/index_pilot.py
```

## Container locale

The first WSL run at `8ce8916` passed the reference and version checks and mapped the synthetic sequences with MashMap. Salmon stopped during synthetic indexing with `locale::facet::_S_create_c_locale name not valid`. No study reads were used. The pinned image provides C.utf8. [Salmon 1.12.0](https://github.com/COMBINE-lab/salmon/blob/v1.12.0/cmake/SalmonDependencies.cmake#L11-L16) uses a Pufferfish revision that explicitly requests [en_US.UTF-8 for numeric logging](https://github.com/COMBINE-lab/pufferfish/blob/5dce7f41a772aa3845095cd9a0539c5cd1cf5716/include/Util.hpp#L31-L38) when [reporting the contig count](https://github.com/COMBINE-lab/pufferfish/blob/5dce7f41a772aa3845095cd9a0539c5cd1cf5716/src/PufferfishBinaryGFAReader.cpp#L133-L142).

The [runtime setup](../scripts/salmon_runtime.sh) creates private aliases for the requested locale in each disposable Salmon container using [LOCPATH](https://man7.org/linux/man-pages/man7/locale.7.html). The aliases provide C.utf8 conventions, including a decimal point and no thousands grouping. A character map probe checks UTF-8 before invoking the program. The synthetic index remains the functional test. The setup also disables the [online version query](https://github.com/COMBINE-lab/salmon/blob/v1.12.0/src/cli/Salmon.cpp#L217-L230) while preserving the explicit version check and network isolation. Record the setup digest for every successful Salmon command. Use the same setup for future runs with this image.

## Synthetic controls

The [Salmon manual](https://salmon.readthedocs.io/en/stable/salmon.html) recommends decoys to help prevent reads from similar genomic regions being assigned to annotated transcripts. For our short 50-base reads, test a 23-base seed. This choice is provisional. The pilot uses Salmon 1.12.0 and keeps transcripts with identical sequences using `--keepDuplicates`. The two copies must both appear in the estimates. Only their combined count is checked because identical sequences cannot distinguish the copies. See the [maintainer discussion](https://github.com/COMBINE-lab/salmon/issues/1008).

The simulated reference has four transcripts, including one identical pair, plus a genomic region that differs from one transcript every 50 bases. MashMap must identify a match spanning at least 1,000 bases. The matched region is appended as a decoy. Generate 16,000 single-end reads of length 50 with a fixed seed. Use an unstranded synthetic library and a fragment length prior of 150 ± 20 bases for this check only.

| Read origin | Simulated reads | Acceptance check |
|---|---:|---|
| Unique transcript | 12,000 | Estimated count within 100 |
| Identical pair | 2,000 | Both IDs present and combined count within 100 |
| Genomic decoy | 2,000 | At least 1,900 classified as decoy, at most 100 assigned to the similar transcript |

Require exactly four target IDs, one decoy, 16,000 processed reads and 13,900 to 14,100 mapped reads. These tolerances test the fixture only. They are unsuitable as quality thresholds for real libraries.

## Human reference calibration

Adapt the [SalmonTools compact decoy method](https://github.com/COMBINE-lab/SalmonTools/blob/master/scripts/generateDecoyTranscriptome.sh) to [MashMap 3](https://github.com/marbl/MashMap/tree/v3.1.3). Convert one-based closed exon coordinates to zero-based half-open intervals before masking. The input check uses the 50,818,468 bases of chromosome 22 and 4,486,302 newly masked bases. Of 15,002 annotated transcript models, 13,695 have at least 500 bases and contribute 32,052,304 query bases. These counts were checked separately against the original GENCODE FASTA. The 500-base segment setting applies only to locating decoy candidates. It does not filter the expression target set.

Run at 80% identity and a 500-base segment length. Validate target intervals in the default PAF output, merge overlapping or adjacent spans and require at least one usable match. Inspect memory and time before extending this to the complete genome. This pilot omits cross-chromosome matches and cannot establish full-genome memory requirements or mapping quality. Decide how to partition the work, audit short targets and verify the full index in a separate step. No differential expression or sample exclusion decisions arise here.

## Observed results, 25 December 2026

![The synthetic read matches the genomic decoy at all 50 bases. The similar transcript differs at base 25.](figures/decoy-control.png)

The example shows bases 19–31 of a 50-base window starting at zero-based offset 4,000 in the [synthetic reference](../scripts/index_pilot.py). The match totals illustrate the sequence difference. They are not Salmon alignment scores. The bar uses the archived pilot totals. Rebuild with `python3 scripts/plot_decoy_control.py` from the repository root using Python, Pillow (tested with 13.0.0) and Segoe UI or DejaVu Sans. These plotting dependencies are optional for the analysis.

The [complete report](../metadata/reference/pilot_result.json) from Ubuntu at `92bd89a` records successful versions, locale probe, synthetic index and quantification, and chr22 mapping. Of 16,000 simulated reads, 14,000 mapped to transcripts and 2,000 were classified as decoys. The estimates were 12,000 for the unique transcript, 1,000 each for the identical pair and zero for the similar transcript. The equal split is an observed property of this fixture and is no guarantee of gene identifiability in biological data.

The chromosome 22 run took 82.73 seconds and peaked at 4,079,226,880 bytes (3.80 GiB, 95% of its 4 GiB limit). It reported 16,755 mappings and 3,640 merged spans with 1,904,475 non-N bases. These measurements justify a different resource strategy before attempting the complete genome. See [the next candidate shard](phase6-decoy-shard.md).
