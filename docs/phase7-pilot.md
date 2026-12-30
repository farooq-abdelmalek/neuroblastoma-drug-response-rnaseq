# Phase 7 | One-library Salmon pilot

## Purpose

Check whether the verified index loads and produces complete, interpretable measurements under the laptop budget. The [design](../metadata/GSE104526_design.tsv) and [lane audit](../metadata/qc/lane_counts.tsv) identify SRR6127388 as GSM2802847, HCI-2509 at 4 h, lane 1. This was the acquisition and QC pilot. Its 19,652,946 untrimmed single-end reads are each 50 bases long. One treated library cannot establish a treatment effect, represent both lanes or settle strandedness for the cohort.

## Pilot result, 27 December 2026

The [verified report](../metadata/quantification/pilot.json) records the first study library at revision `53ea962`. Salmon assigned 18,257,485 of 19,652,946 reads to transcripts (92.90%), classified 44,073 as decoys (0.22%) and left 1,351,388 in neither category (6.88%). The 100% compatibility figure applies to the assigned fragments. It is expected for an unstranded call and cannot establish assignment accuracy.

Salmon inferred U. Forward mappings accounted for 9,883,724 of 19,659,142 orientation counts (50.28%). The [16-library comparison](phase7-review.md) checked strand balance and inferred library type independently for every library across both lanes.

All 646,577 targets were present, of which 101,989 had nonzero estimated counts. A positive estimate alone cannot establish that an isoform was uniquely identifiable. The estimated counts summed to 18,257,484.997, within rounding of the mapped total. TPM summed to 1,000,000.00011.

The container took 841.43 seconds, peaked at 3.50 GiB and used 31.93 MiB of observed task storage. The Nextflow trace measures the Python supervisor separately. Use the container measurement for memory planning.

## Run from the Ubuntu checkout

Start Docker Desktop with the same local image and the existing [Phase 6 index](phase6-index.md). Use a clean checkout.

```bash
bash scripts/quant.sh
```

[Nextflow](../quant.nf) 26.04.9 schedules one local task. The [Python supervisor](../scripts/quant_pilot.py) launches the pinned Salmon 1.12.0 container through the same bounded Docker runner as Phase 6. The supervisor runs on the host. Docker runs only the quantifier with networking disabled. It mounts one FASTQ and the index read-only. The pilot has no batch mode.

- Require 36 GiB free on Ubuntu and C: before launch. The 30 GiB reserve is included.
- Limit the container to four CPUs and 8 GiB with no extra swap. Stop at 20 minutes of container runtime, 2 GiB of observed task output or 32 GiB free. Sampling is periodic. Preflight, scheduling and output checks add time. Nextflow's JVM heap is capped at 1 GiB separately.
- Check the acquisition records, pilot FASTQ, all index hashes and transcript map before using the cache. A new task repeats the input checks before Docker starts. The cache key includes the revision and the recipe fingerprint. A successful cached task still needs output validation.
- Save the trace, logs, checksum evidence and Salmon output under a new `../results/GSE104526/quant_pilot/run.*/` directory. Leave the Nextflow work directory intact for resume. Only `summary.json` is needed for review. A failed validation leaves the files available for diagnosis.

## Interpretation

Use selective alignment and `-l A` for inference. The [Salmon manual](https://salmon.readthedocs.io/en/stable/salmon.html) describes U (unstranded), SF (forward) and SR (reverse). Follow the [statistical plan](statistical-analysis-plan.md) with an assumed fragment mean of 150 bp and SD of 20 bp. The single-end reads cannot measure that distribution. The [140 and 190 bp refits](phase10-sensitivity.md#results-across-fragment-lengths) address sensitivity to this assumption.

Read the [Salmon output definitions](https://salmon.readthedocs.io/en/stable/file_formats.html) alongside the [versioned format counters](https://github.com/COMBINE-lab/salmon/blob/v1.12.0/include/salmon/internal/quant/ReadExperiment.inl#L240-L348). Mapping percentage uses all processed reads. Compatibility uses assigned fragments. SF and SR mapping counts can count multiple alignments per fragment. Do not equate their sum with the number of reads.

The review checks read accounting, decoy count, inferred format, compatibility, transcript identifiers and lengths, finite abundance estimates, positive effective lengths and TPM normalization. Inspect the inferred format, strand balance, mapping and resource use before scaling. An unexpected call prompts review. A low mapping percentage alone does not justify exclusion. The batch repeated these checks for each library. Preserve fractional estimates and effective lengths for later tximport. No differential expression or gene ranking is part of this pilot.
