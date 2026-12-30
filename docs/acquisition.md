# FASTQ acquisition for GSE104526

On 24 December 2026, the study regenerated **16 single-end FASTQs** from [NCBI SRA on AWS](https://www.ncbi.nlm.nih.gov/sra/docs/sra-aws-download/). All 340,194,313 reads were 50 bases long, for a total of 17,009,715,650 bases. The compressed files occupied 17,547,811,763 bytes (16.34 GiB).

[GEO GSE104526](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104526), [ENA PRJNA412925](https://www.ebi.ac.uk/ena/browser/view/PRJNA412925) and SRA study SRP119279 describe the same experiment. Each reported biological sample has one run, with four samples per treatment and time combination. GEO describes poly(A) RNA selection. The archive's broader cDNA label does not specify that detail.

## Verify the study files

From the repository root, check the [ENA manifest](../metadata/ena_PRJNA412925.tsv) against the design and audit the [archived acquisition records](../metadata/acquisition/sra_acquisition_summary.json). These checks work without downloading reads.

```bash
python3 scripts/acquire_fastq.py --check-manifest
python3 scripts/audit_acquisition.py
```

With the original SRA-derived FASTQs available, also compare all 16 SHA-256 values against the archived records.

```bash
python3 scripts/audit_acquisition.py --raw-dir ../data/GSE104526/raw
```

The [acquisition audit](phase4-acquisition.md) covers file integrity and read counts. The [quality review](phase5-review.md) covers sequencing quality and sample retention.

## How the study obtained the reads

The ENA file report matched the manifest saved on 23 December 2026. The first FASTQ request returned HTTP 403, followed by connection failures. An HTTPS HEAD request for the same run in SRA returned HTTP 200. The study therefore used SRA for all 16 runs and retained the ENA report for comparison.

**Prerequisite for replay.** Both SRA scripts read `../data/GSE104526/provenance/ena_live.tsv`, saved by the original ENA download attempt. A fresh clone lacks this file. The manifest check alone does not create it. The commands below document that run. See the [rerun guide](reproduction.md#what-a-full-rerun-requires) before starting a new acquisition. Use separate data directories for ENA and SRA downloads because the two routes use the same filenames.

### Storage and software

In Ubuntu, run the commands from the repository root. Paths below `../data/GSE104526/` include `raw/` for final FASTQs and `provenance/` for run records. Keep reads, partial files and logs outside Git.

Check the Ubuntu `BasePath` under `HKCU:\Software\Microsoft\Windows\CurrentVersion\Lxss` in Windows and the disk image location in Docker Desktop. Substitute the host mount for `/mnt/c` if the backing drive differs. The [WSL virtual disk](https://learn.microsoft.com/en-us/windows/wsl/vhd-size) reported 952 GiB free at setup. The physical host had much less.

Each storage check includes **35 GiB for computation and a 30 GiB free-space reserve** on both the Linux filesystem and the host volume.

| Route | Additional space required |
|---|---|
| SRA pilot | Original ENA estimate of 14.90 GiB, the 625 MiB SRA archive and 2 GiB for the pilot FASTQ |
| SRA batch | Unused portion of the 25 GiB retained FASTQ cap plus space for one archive, initially the largest |
| ENA download | Remaining compressed ENA files from the manifest |

The [pilot script](../scripts/acquire_sra_pilot.py) pins the linux/amd64 [NCBI SRA Toolkit image](https://hub.docker.com/r/ncbi/sra-tools/tags) by digest. The version checks covered `vdb-validate`, `fastq-dump` and `fasterq-dump` 3.4.1. The conversion used `fastq-dump`.

### Pilot run SRR6127388

```bash
python3 tests/test_sra_pilot.py
python3 scripts/acquire_sra_pilot.py --host-volume /mnt/c
```

The pilot took 10 min 34 s and left about 100 GiB free on the host. It retained the archive, FASTQ, logs and `pilot_summary.json` in `sra_pilot/SRR6127388/`. The [first entry in the batch record](../metadata/acquisition/sra_acquisition_summary.json#L7) preserves the pilot result.

| File | Bytes | SHA-256 |
|---|---:|---|
| SRA archive | 655,449,113 | `509eea3d8a4b73ca67e7062d7e34dc7ed7ecf7a0fe7224cb4b99835bfe2db1df` |
| Regenerated FASTQ | 1,024,738,471 | `0572c8be0c50491fc7eebc7b4146ad603dd66fce6edd592a633776ea243ac843` |

The ENA FASTQ for this run was listed at 934,754,263 bytes. Its published MD5 applies only to that compressed file. The S3 multipart ETag identifies the archive object and cannot serve as a whole-file MD5.

After `vdb-validate` checked the archive, offline conversion streamed the reads into gzip without storing an uncompressed FASTQ. A full scan checked gzip integrity, sequence and quality characters, lengths and totals. The pilot contained 19,652,946 reads and 982,647,300 bases. Quality scores varied within 19,630,423 reads. This helps detect [simplified quality scores](https://www.ncbi.nlm.nih.gov/sra/docs/sra-data-formats/) but cannot establish agreement with every original ENA quality score.

### Batch of 16 runs

The [batch script](../scripts/acquire_sra.py) requires `--discard-verified-sra`. **This flag deletes temporary SRA archives.** Before removing a named archive, the script verifies its size and SHA-256, saves the validated FASTQ in `raw/` and records its provenance. It retains the FASTQs, ENA evidence and diagnostic logs.

```bash
python3 tests/test_sra_batch.py
python3 scripts/acquire_sra.py --host-volume /mnt/c --discard-verified-sra
```

The script compares the saved and current ENA reports with the manifest, then records all 16 [SRA object identities](../metadata/acquisition/sra_sources.json) using HTTPS HEAD requests. It rechecks those identities on subsequent runs. The batch reused the pilot FASTQ after verifying its SHA-256 and processed the other 15 runs sequentially. Every run passed the archive and FASTQ checks.

Local records include `provenance/sra_sources.json`, `provenance/sra_records/<run>.json` and `provenance/sra_acquisition_summary.json`. Success requires matching totals across all 16 runs within the 25 GiB cap.

### Interrupted transfers

An interrupted SRA download can resume against the recorded object identity. A failed FASTQ conversion leaves a partial file for inspection. Document the failure before replacing any partial file. If `provenance/acquisition.lock` remains after an interruption, confirm that no downloader is running before treating it as stale.

## Alternative route using ENA files

The [ENA downloader](../scripts/acquire_fastq.py) compares accession identities, paths, byte counts, MD5 values and read and base totals against a live [file report](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/file-reports.html). Any discrepancy stops the transfer. Use this route only in a separate workspace with its own `../data/` directory.

```bash
python3 tests/test_acquisition.py
python3 scripts/acquire_fastq.py --download --host-volume /mnt/c
```

The [ENA archive](https://ena-docs.readthedocs.io/en/latest/retrieval/) listed 15,999,909,777 compressed bytes (14.90 GiB). The downloader uses [curl](https://curl.se/docs/manpage.html) over HTTPS, one file at a time. Rerunning resumes `.part` files from the saved byte offset. Each file must match its published size and MD5 and decode completely before it receives its final name. Existing files are rechecked. The script leaves corrupt files in place for investigation.

For a completed ENA download only, recheck all 16 files against the saved metadata.

```bash
python3 scripts/acquire_fastq.py --verify-only
```

The download writes `provenance/acquisition_summary.json` and the recheck writes `provenance/verification_summary.json`. These checks cover compressed file identity and gzip integrity. They do not count individual FASTQ records.

See also the [NCBI extraction and validation documentation](https://github.com/ncbi/sra-tools/wiki/08.-prefetch-and-fasterq-dump).
