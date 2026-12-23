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
