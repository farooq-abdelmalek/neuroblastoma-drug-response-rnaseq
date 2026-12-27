# Phase 7 | One-library Salmon pilot

## Purpose

Check whether the verified index loads and produces complete, interpretable measurements under the laptop budget. The [design](../metadata/GSE104526_design.tsv) and [lane audit](../metadata/qc/lane_counts.tsv) identify SRR6127388 as GSM2802847, HCI-2509 at 4 h, lane 1. This was the acquisition and QC pilot. Its 19,652,946 untrimmed single-end reads are each 50 bases long. One treated library cannot establish a treatment effect, represent both lanes or settle strandedness for the cohort.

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

Use selective alignment and `-l A` for inference. The [Salmon manual](https://salmon.readthedocs.io/en/stable/salmon.html) describes U (unstranded), SF (forward) and SR (reverse). Follow the [approved plan](statistical-analysis-plan.md) with an assumed fragment mean of 150 bp and SD of 20 bp. The single-end reads cannot measure that distribution. The planned 140 and 190 bp sensitivity runs remain separate.

Read the [Salmon output definitions](https://salmon.readthedocs.io/en/stable/file_formats.html) alongside the [versioned format counters](https://github.com/COMBINE-lab/salmon/blob/v1.12.0/include/salmon/internal/quant/ReadExperiment.inl#L240-L348). Mapping percentage uses all processed reads. Compatibility uses assigned fragments. SF and SR mapping counts can count multiple alignments per fragment. Do not equate their sum with the number of reads.

The review checks read accounting, decoy count, inferred format, compatibility, transcript identifiers and lengths, finite abundance estimates, positive effective lengths and TPM normalization. Inspect the inferred format, strand balance, mapping and resource use before scaling. An unexpected call prompts review. A low mapping percentage alone does not justify exclusion. Every library still needs its own checks before pooling. Preserve fractional estimates and effective lengths for later tximport. No differential expression or gene ranking is part of this pilot.
