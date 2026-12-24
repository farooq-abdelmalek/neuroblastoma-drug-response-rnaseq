# Phase 4 - Public FASTQ acquisition

## Scope and evidence

Original study: [GSE104526](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104526), [PRJNA412925](https://www.ebi.ac.uk/ena/browser/view/PRJNA412925), SRP119279. The tracked ENA TSV is a snapshot from Phase 1 (23 December 2026), reduced to the approved study. It records file path, byte count, published MD5, archive read/base counts and accession identity for all 16 single-end FASTQs. It is not a record of files already downloaded. The acquisition script independently compares all fields to a live ENA filereport before any large transfer; discrepancies stop acquisition.

The archive lists 15,999,909,777 compressed bytes (14.90 GiB), 340,194,313 reads/spots, and 17,009,715,650 bases. Exactly one run per reported biological sample; 4 samples per time-by-treatment group. The archive's cDNA selection field does not replace the GEO protocol annotation of poly(A) RNA. Read lengths and actual record counts remain to be tested in Phase 5.

## Preflight and run in Ubuntu

The project root is the original local directory under ~/projects/bulk-rnaseq/ngp-hci2509-rnaseq even though its GitHub repository was renamed. The raw files are sibling data under ~/projects/bulk-rnaseq/data/GSE104526/raw; provenance is under data/GSE104526/provenance. Confirm the Windows backing volume of Ubuntu's virtual disk (in an ordinary PowerShell, inspect HKCU:\Software\Microsoft\Windows\CurrentVersion\Lxss for the Ubuntu BasePath). Also confirm Docker's disk-image location in Docker Desktop settings for later analysis. If the Ubuntu disk is on C:, use /mnt/c; do not assume the virtual 952 GiB is physical free space.

Run from repository root:

```bash
python3 scripts/acquire_fastq.py --check-manifest
python3 tests/test_acquisition.py
python3 scripts/acquire_fastq.py --download --host-volume /mnt/c
```

Substitute the confirmed host volume. The downloader requires room for remaining archive bytes plus 35 GiB of project allowance and 30 GiB host headroom, both on the native Linux filesystem and the host backing mount. It transfers one file at a time using HTTPS and curl. Interrupted partial files retain their .part suffix, and rerunning uses the existing byte offset. Each file must match ENA byte length and MD5, and the complete gzip stream must decode successfully before promotion to its final name. Existing final files are rechecked. MD5 here verifies identity to the public archive, not cryptographic security. No automatic deletion or replacement of corrupted files; investigate errors and supply a clean partial only after documenting the issue. If a stale acquisition.lock remains after abrupt termination, first ensure no downloader is running.

For a separate local recheck after all acquisitions:

```bash
python3 scripts/acquire_fastq.py --verify-only
```

The script generates acquisition_summary.json outside Git with the live metadata comparison, file-by-file evidence and total verified bytes. A PASS requires all 16 files, not a subset. Keep compressed files, logs and partials outside Git; commit only minimal reviewed manifest and verification evidence. No read trimming, counting of actual FASTQ records, expression analysis or quality interpretation occurs in this phase.

## Sources

- [ENA file reports](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/file-reports.html)
- [ENA data retrieval](https://ena-docs.readthedocs.io/en/latest/retrieval/)
- [curl manual](https://curl.se/docs/manpage.html)
- [WSL virtual disk space](https://learn.microsoft.com/en-us/windows/wsl/vhd-size)

## Alternative SRA pilot (24 December 2026)

The live ENA report matched the frozen manifest, but the first ENA FASTQ transfer returned HTTP 403 then connection failures. The NCBI public SRA object for the same run, SRR6127388, returned HTTP 200 on HEAD (655449113 bytes, ETag and version ID recorded in the pilot script). The user verified fastq-dump, fasterq-dump and vdb-validate 3.4.1 on Ubuntu with the pinned amd64 image. No successful biological file acquisition has yet been reported.

```bash
python3 tests/test_sra_pilot.py
python3 scripts/acquire_sra_pilot.py --host-volume /mnt/c
```

This command uses only the pilot run, retains the prior ENA evidence, resumes a partial SRA download against the observed object identity, and checks the SRA archive using vdb-validate. The archive is converted offline without an uncompressed FASTQ on disk. A complete gzip scan checks sequence and quality lengths/characters, number of reads, total bases and within-read quality variation. Variable quality is an additional screen against simplified qualities, not proof of byte-identical ENA quality scores. The generated FASTQ has a local SHA-256, not an ENA MD5 match. The S3 multipart ETag is an object identity token, not a whole-file MD5. Neither the pilot archive nor FASTQ is automatically deleted; outputs and logs are isolated in sibling data/GSE104526/sra_pilot/SRR6127388, outside Git and the final raw directory. The script reserves the original projected dataset budget plus 625 MiB SRA and 2 GiB pilot FASTQ allowance, in addition to the 30 GiB host free floor already included. Failed extraction partials require review rather than overwrite. No batch download is authorized by this pilot, and a successful result is not Phase 4 completion.

- [NCBI public SRA data on AWS](https://www.ncbi.nlm.nih.gov/sra/docs/sra-aws-download/)
- [NCBI SRA data formats](https://www.ncbi.nlm.nih.gov/sra/docs/sra-data-formats/)
- [NCBI SRA Toolkit Docker tags](https://hub.docker.com/r/ncbi/sra-tools/tags)
- [NCBI extraction and validation documentation](https://github.com/ncbi/sra-tools/wiki/08.-prefetch-and-fasterq-dump)

### Pilot outcome and batch gate

User-reported pilot completed on 24 December 2026 in 10 min 34 s. SRR6127388: 19,652,946 reads, 982,647,300 bases, all length 50; 19,630,423 reads show within-read quality variation. SRA archive 655,449,113 bytes, validated by vdb-validate, SHA-256 `509eea3d8a4b73ca67e7062d7e34dc7ed7ecf7a0fe7224cb4b99835bfe2db1df`. Regenerated FASTQ 1,024,738,471 bytes, SHA-256 `0572c8be0c50491fc7eebc7b4146ad603dd66fce6edd592a633776ea243ac843`. ENA listed 934,754,263 compressed bytes; this is not a byte-identical ENA file. Host free space was approximately 100 GiB after the pilot. At the observed compression ratio, 16 runs might occupy about 16.34 GiB, not a guaranteed estimate; enforce a 25 GiB retained FASTQ cap, 35 GiB future computation allowance and 30 GiB host free reserve plus one current archive. The preflight uses physical backing-volume free space, not virtual WSL capacity.

```bash
python3 tests/test_sra_batch.py
python3 scripts/acquire_sra.py --host-volume /mnt/c --discard-verified-sra
```

The batch refreshes exact ENA metadata, freezes all SRA object identities via HTTPS HEAD before transferring reads, and checks those identities again on reruns. It reuses the pilot after comparing SHA-256 with the reviewed report, then processes remaining runs sequentially. The explicit `--discard-verified-sra` flag authorizes deletion of only the named, SHA-256-verified temporary SRA archive after validated FASTQ promotion and durable per-run provenance. All FASTQs, original ENA provenance and diagnostic logs are preserved. No other projects, images or data are removed. A failed transfer can be resumed against the frozen identity. Failed FASTQ conversion partials stop for review. Reports are written outside Git, including `provenance/sra_sources.json`, `provenance/sra_records/<run>.json` and `provenance/sra_acquisition_summary.json`. Final success requires exact totals for all 16 runs and the 25 GiB cap. Phase 4 is not complete until actual batch results are reviewed.
