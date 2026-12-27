# Phase 6 | Build and verify the Salmon reference

## Inputs and choice

Use the [audited extended candidates](phase6-genome.md) with all 646,577 primary transcript IDs. Extended minimap2 is the feasible partial-decoy method chosen for this build. The [chromosome 22 comparison](phase6-scale.md) found more genomic errors than the combined pilot on its selected simulation panel. Retain this limitation. No study read entered the comparison.

[Salmon 1.12.0](https://salmon.readthedocs.io/en/stable/salmon.html#preparing-transcriptome-indices-mapping-based-mode) supports partial decoys. The digested [Salmon image](../metadata/reference/pilot_images.json), [locale setup](../scripts/salmon_runtime.sh) and k = 23 match the [capacity run](phase6-capacity.md). Keep duplicate transcript IDs. Put all genomic intervals after the transcripts and supply a separate list of their names. [Pufferfish](https://github.com/COMBINE-lab/pufferfish/blob/5dce7f41a772aa3845095cd9a0539c5cd1cf5716/src/FixFasta.cpp#L247-L284) can drop duplicate decoys even with duplicate retention enabled.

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
- Reconcile mapped, unmapped and decoy outcomes. Require transcript matches among transcript probes and decoy rejections among genomic probes. Review their actual numbers before moving on. Require exactly one output row per transcript ID, including short targets. An ID in the output does not establish mappability.
- Independently identify identical forward sequences. Verify every omitted genomic ID against the retained ID in the duplicate table, the log count and the indexed decoy total. Reject unexplained losses.
- Verify unchanged index hashes after loading. Only then publish under `../references/gencode_v50/compact_decoy_v2/salmon_v50_extended_k23/idx`. Repeated successful calls check the saved artifact. The JSON report under `../work/reference_index/` records the software, input checksums, resource observations, synthetic outcomes and index file hashes.

No study FASTQs are read. Check the report before approving progression beyond Phase 6.
