# Phase 6 | Build and verify the Salmon reference

## Verified build, 27 December 2026

The [WSL report](../metadata/reference/salmon_index.json) at `5c99726` records a 1.87 GiB index with 12 hashed files. The build took 1,008.50 s, reached the 8 GiB container ceiling and used up to 7.68 GiB of observed scratch space. Docker recorded no memory kill. Loading and testing took 10.68 s at a 3.37 GiB peak. The subsequent [single-library pilot](phase7-pilot.md#pilot-result-27-december-2026) peaked at 3.50 GiB. The [maximum across all 16 libraries](phase7-review.md#resources-and-reproducibility) was 3.54 GiB.

All 646,577 transcript IDs appeared in the output. The 27 targets shorter than k = 23 still require caution. Of 90,834 input genomic intervals, 731 matched earlier decoys and 18 matched transcripts exactly. Salmon retained 90,085 decoys. The indexer reconciled every omitted ID with the duplicate table and log.

| Synthetic 50-base probes | Total | Mapped to a transcript | Classified as decoy | Unmapped |
|---|---:|---:|---:|---:|
| Transcript source | 16,384 | 16,327 | 0 | 57 |
| Genomic candidate source | 9,084 | 1,688 | 4,908 | 2,488 |

The transcript mapping total matches the capacity run. Mapping to any transcript does not identify the correct source transcript. The genomic probes deliberately sample regions selected for similarity to transcripts. Some 50-base segments can be shared even when the complete sequences differ. The 18.58% transcript mapping fraction in this selected panel cannot estimate a study error rate.

Run `python3 scripts/audit_index.py` for the offline evidence checks or add `--local` for the saved files and per-read outcomes. The `--overlap` option includes those checks and scans both orientations of the genomic probes against the original transcript sequences. It counts probes with and without exact matches separately for each outcome. An exact match establishes sequence sharing. Absence of an exact match leaves possible approximate alignments. Neither category measures expression. The audit never rebuilds the index.

## Exact matches in the final reference

The [WSL audit](../metadata/reference/salmon_overlap.txt) at `c45b0be` verified all 12 installed files and compared both orientations of each genomic probe with the primary transcript sequences. Each observation is one probe, so identical sequences may contribute more than once.

![Of 2,762 genomic probes with an exact transcript match, 1,688 mapped to transcripts and 1,074 remained unmapped. Of 6,322 without a match, 4,908 were classified as decoys and 1,414 remained unmapped.](figures/probe-overlap.png)

Every genomic probe mapped to a transcript had an exact match somewhere in the transcript reference. Those 50 bases alone cannot establish the source. The scan does not identify which transcript Salmon chose or explain why 1,074 shared probes remained unmapped. None of the 6,322 probes without an exact match mapped to a transcript in this panel.

Run `python3 scripts/overlap_results.py` to check the archived report hashes and reconcile all three outcome totals without rebuilding or accessing study reads. The [Phase 7 pilot](phase7-pilot.md) used the verified index.

## Inputs and choice

The index combined the [audited extended minimap2 candidates](phase6-genome.md) with all 646,577 primary transcript IDs. The extended filter made a partial-decoy reference feasible within the available resources. The [chromosome 22 comparison](phase6-scale.md) found more genomic errors than the combined pilot on its selected simulation panel. This limitation applies to the choice of reference. The comparison used simulated reads only.

[Salmon 1.12.0](https://salmon.readthedocs.io/en/stable/salmon.html#preparing-transcriptome-indices-mapping-based-mode) supports partial decoys. The digest-pinned [Salmon image](../metadata/reference/pilot_images.json), [locale setup](../scripts/salmon_runtime.sh) and k = 23 match the [capacity run](phase6-capacity.md). Keep duplicate transcript IDs. Put all genomic intervals after the transcripts and supply a separate list of their names. [Pufferfish](https://github.com/COMBINE-lab/pufferfish/blob/5dce7f41a772aa3845095cd9a0539c5cd1cf5716/src/FixFasta.cpp#L247-L284) can drop duplicate decoys even with duplicate retention enabled.

## Run inside the existing Ubuntu checkout

```bash
python3 scripts/genome_results.py
python3 -u scripts/build_reference_index.py
```

The first command audits the archived summary. The build rechecks the primary reference, all 25 group reports and FASTAs, and the complete assembled hash. The group report hashes bind this run to the existing checkpoints, including their timings. A new search on another machine produces new evidence even if the FASTAs match. Reconcile and register its own report before indexing.

Use one offline Docker container at a time with four CPUs, 8 GiB and no additional swap. Require 46 GiB free before launch. The runner samples disk usage every few seconds and stops at 14 GiB working files or 32 GiB free space to protect the 30 GiB reserve. Avoid simultaneous heavy workloads. Index and synthetic load share a 20-minute timer after input preparation. Verification and hashing add time. A stopped index build cannot resume mid-build. Check its report before retrying.

## What counts as a pass

- Inventory and hash every index file. Preserve the completed build in a pending directory before synthetic validation. If less than one minute remains, repeat the same command following the explicit pause message. A load failure leaves the completed index pending for investigation.
- Recheck the capacity panel of 16,384 transcript-derived 50-mers. Add one centered 50-mer from every tenth genomic interval in FASTA order, starting at the first (9,084 probes). These are functional controls with possible sequence ambiguity. They do not measure error rates for the study.
- Reconcile mapped, unmapped and decoy outcomes. Require transcript matches among transcript probes and decoy rejections among genomic probes. Compare the counts with the archived probe outcomes. Require exactly one output row per transcript ID, including short targets. An ID in the output does not establish mappability.
- Independently identify identical forward sequences. Verify every omitted genomic ID against the retained ID in the duplicate table, the log count and the indexed decoy total. Reject unexplained losses.
- Verify unchanged index hashes after loading. Only then publish under `../references/gencode_v50/compact_decoy_v2/salmon_v50_extended_k23/idx`. Repeated successful calls check the saved artifact. The JSON report under `../work/reference_index/` records the software, input checksums, resource observations, synthetic outcomes and index file hashes.

The index checks use synthetic probes only. The [library review](phase7-review.md) reports mapping and read accounting for the study FASTQs.
