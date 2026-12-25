# Phase 6A | GENCODE reference preparation

Run in Ubuntu WSL2 from the project checkout. The backing drive is C:. This stage uses Python, curl and the standard library. The next stages will use the verified outputs for building decoys and indexing. No samples are processed here.

```bash
python3 tests/test_reference.py
python3 scripts/prepare_reference.py --prepare
```

Source: [GENCODE release 50](https://www.gencodegenes.org/human/release_50.html), GRCh38.p14. Use the comprehensive PRI GTF, ALL transcript FASTA and PRI genomic FASTA. PRI refers to genomic regions, not the curated GENCODE Primary transcript subset. The provider's [release statistics](https://www.gencodegenes.org/human/stats_50.html) refer to main chromosomes and cannot serve as exact PRI counts.

The script keeps compressed inputs in `../references/gencode_v50/`. Its initial check requires a 30 GiB free floor plus a 6 GiB working allowance on the physical host and in WSL. This is a conservative planning allowance for this step only. Keep other storage-intensive jobs paused. The script first requests MD5SUMS over HTTPS. A missing checksum or failed download stops the run. Review any checksum mismatch before continuing. Interrupted transfers retain a partial file for resumption. Source MD5 checks detect transfer errors, and local SHA-256 records support rechecks. Preserve the manifest and JSON report to pin the observed release before indexing.

The script reads compressed genome sequence lengths, checks GTF coordinates, sums transcript exon lengths, and reconciles exact versioned FASTA identifiers with gene IDs and lengths. It preserves PAR suffixes and all represented biotypes. Transcript IDs with identical sequences remain separate here. FASTA-only IDs are listed for review. Each PRI transcript must appear once. The check compares metadata and lengths, without reconstructing sequences from genome bases.

Successful outputs in `primary/` include `primary.fa.gz`, `tx2gene.tsv`, `outside_primary.tsv` and `report.json`. Review the report and counts, duplicate sequence handling, transcript lengths below 31 bases and index resource requirements before choosing k and building a [decoy-aware Salmon reference](https://salmon.readthedocs.io/en/stable/salmon.html). Record the resulting index recipe and checksums before sample quantification. An existing complete output is rechecked on rerun. Failed builds discard only the current temporary product directory. The downloaded references and original FASTQs remain in place.
