# Phase 7 | Primary transcript quantification

## Scope

Use the [approved plan](statistical-analysis-plan.md) and [reviewed pilot](phase7-pilot.md). Keep the same Salmon 1.12.0 image, locale, index, input checks, automatic library inference, selective alignment, and single-end prior (mean 150 bp, SD 20 bp). Each task mounts one FASTQ and the index read-only. No FASTQ trimming, deduplication, gene-level tests or sample exclusions occur here. The 140 and 190 bp sensitivity analyses remain separate.

## Run on the existing WSL installation

From a clean checkout, with Docker Desktop running and the saved pilot in place, run `bash scripts/quant_batch.sh` for all remaining libraries. To schedule at most three new libraries, use `bash scripts/quant_batch.sh 3`. The limit applies only to new work. Repeat to continue. Keep the computer awake and connected to power.

The [wrapper](../scripts/quant_batch.sh) shares the pilot lock and checks acquisition evidence and software. The [batch controller](../scripts/quant_batch.py) finds the original summary by its archived checksum, checks the local output against it, and copies only the four hashed artifacts and run record into the primary results. It retains the original pilot. A newly generated pilot on another installation will have different runtime evidence and requires a separate review before adoption.

[Nextflow](../quant_batch.nf) schedules one new library at a time. The supervisor uses the same Docker limits of four CPUs, 8 GiB and no extra swap. Start with at least 36 GiB available on Ubuntu and C:. Check disk space during each task with a 32 GiB stop threshold and 2 GiB observed task output limit. The 30-minute per-container time limit excludes preflight and output checks.

At pilot throughput, 320,541,367 remaining reads project to about 229 minutes of Salmon runtime. The deepest library alone projects to 19.2 minutes. Library composition and laptop load may change these times. Fifteen times the pilot output size is about 479 MiB. This estimate excludes logs, WSL disk allocation and sensitivity analyses.

## Checkpoints and review

The final summary records the share of estimated fragment counts assigned to the top 10 and top 100 transcript IDs in each library. These descriptive measures help investigate concentration alongside raw read duplication. Short shared sequences can split counts between transcripts, so the measures cannot distinguish biological abundance from PCR duplication.

The results directory is `../results/GSE104526/quant_primary/<run>/out/`. Each new task verifies its output in the work directory before moving the folder atomically on the same filesystem. The task receipt is never sufficient for reuse. Nextflow task caching is disabled here. Rerunning the wrapper checks the stored recipes, hashes, transcript rows and read accounting before scheduling only missing libraries. Keep the same checkout during a batch. If a library was interrupted mid-run, that library starts over.

The wrapper writes traces and summaries under `../work/quant_primary/session.*/`. A conflicting strand call stops the batch for review and preserves the output. A completed primary run requires all 16 accessions and 340,194,313 processed reads. Check mapping percentages, decoys, orientation, compatibility and abundance concentration across groups and lanes before interpreting expression. Pay particular attention to SRR6127402 and SRR6127403 from [raw QC](phase5-review.md). Record any concerns without discarding samples automatically. See [Salmon output definitions](https://salmon.readthedocs.io/en/stable/file_formats.html).
