# Phase 4 — acquisition execution and audit (24 December 2026)

## Evidence and outcome

The original ENA file manifest remains unchanged. Live ENA metadata matched all 16 samples before both original and revised transfers. The original ENA FASTQ network transfer failed. The revised approach retrieved the same public run accessions from the NCBI SRA Open Data archive using HTTPS and a digest-pinned NCBI SRA Toolkit 3.4.1 container. Pilot SRR6127388 passed and its identical SHA-256 FASTQ was reused. No biological sample was removed or added. All 16 SRA archives passed vdb-validate, and their regenerated FASTQs passed complete gzip and record structure, 50-base length, quality-string and exact read/base count validation. Per-run SHA-256 and source object identities are recorded in `metadata/acquisition/`. These are newly regenerated FASTQs, not verified byte-identical copies of ENA FASTQs; variable quality within 339,626,486 reads supports non-Lite quality data, not an independent comparison of all original quality values.

| Metric | Result |
|---|---:|
| Validated single-end libraries | 16/16 |
| Reported biological samples | 16 |
| Reads | 340,194,313 |
| Bases | 17,009,715,650 |
| Read length | 50 bp |
| Compressed FASTQ bytes | 17,547,811,763 |
| Compressed FASTQ GiB | 16.34 |
| Retained FASTQ cap | 25 GiB |
| Batch elapsed | 2 h 40 min 48 s (including pilot reuse; excluding original pilot) |
| Windows backing volume free after batch | 83G (df -h) |

The 24 December 2026 terminal output recorded `du -sh` values of 17G for `raw`, 184K for `sra_work` and 24K for `sra_pilot` after verified temporary archives were removed. All 16 raw FASTQs remained. At that point `df -h` showed 935G available in the virtual Linux filesystem and 83G on the Windows drive. Space freed inside WSL may take time to appear on the host. For a rerun, check current free space on both volumes and keep a 30 GiB host reserve.

Reproduce the evidence-only audit and optionally rehash actual input files:

```bash
python3 scripts/audit_acquisition.py
python3 scripts/audit_acquisition.py --raw-dir ../data/GSE104526/raw
```

These checks establish file integrity and agreement with the archive counts. The [subsequent quality review](phase5-review.md) examined read quality, adapter content and sequence composition before expression analysis. Neither check independently replicates the biological experiment. The repository tracks code, documentation and compact evidence files. Credentials, sequence reads, archives and reference files stay outside Git.

Sources: [GEO GSE104526](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104526), [ENA PRJNA412925](https://www.ebi.ac.uk/ena/browser/view/PRJNA412925), [NCBI public SRA on AWS](https://www.ncbi.nlm.nih.gov/sra/docs/sra-aws-download/), [NCBI SRA data formats](https://www.ncbi.nlm.nih.gov/sra/docs/sra-data-formats/).
