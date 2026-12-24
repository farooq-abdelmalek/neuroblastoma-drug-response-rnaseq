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

The owner reported `du -sh`: raw 17G, sra_work 184K, sra_pilot 24K. Explicit verified-archive cleanup succeeded to the resolution of these measurements; no raw FASTQ was deleted. The virtual Linux free space is 935G and does not determine physical host capacity. Windows free space may not immediately recover after deleting WSL data. Preserve 30 GiB host free and reassess the next phase's space before processing.

Reproduce the evidence-only audit and optionally rehash actual input files:

```bash
python3 scripts/audit_acquisition.py
python3 scripts/audit_acquisition.py --raw-dir ../data/GSE104526/raw
```

This verifies the reported outputs, not the biological quality of the reads. The next phase will evaluate read quality, adapter content, sequence composition and other technical QC before any expression analysis. The data are public; only small evidence files, documentation and code are tracked. No credentials, sequence reads, archives or reference files are committed. The initial local acquisition evidence review does not itself constitute an independent scientific replication or audit of the original biological experiment.

Sources: [GEO GSE104526](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104526), [ENA PRJNA412925](https://www.ebi.ac.uk/ena/browser/view/PRJNA412925), [NCBI public SRA on AWS](https://www.ncbi.nlm.nih.gov/sra/docs/sra-aws-download/), [NCBI SRA data formats](https://www.ncbi.nlm.nih.gov/sra/docs/sra-data-formats/).
