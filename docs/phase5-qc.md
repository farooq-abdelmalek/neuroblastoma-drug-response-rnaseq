# Phase 5 | Raw single-end read quality

See the [quantitative review and confirmed lane decision](phase5-review.md).

Run from the Ubuntu checkout with Docker Desktop running. The launcher checks acquisition evidence and rehashes the inputs. Keep at least 35 GiB free before launch (30 GiB protected plus a provisional 5 GiB allowance). It uses the two BioContainers digests recorded in metadata/qc after the first Ubuntu run. A conflicting local digest stops execution.

1. Run bash scripts/qc.sh pilot. The synthetic 10,000-read fixture and SRR6127388 are isolated. Review task status, runtime, memory and disk usage. The fixture is never included in the sample set.
2. After pilot review, run bash scripts/qc.sh batch. This produces a complete 16-run set including the cached SRR6127388 pilot when available. Two FastQC jobs at most run concurrently. MultiQC consumes their ZIP files through the workflow channel.
3. Review the batch FastQC ZIPs and HTML, MultiQC report and data, module_status.json, versions, digests and traces. Each sample must match its expected run, depth and 50 bp length. Each MultiQC identifier must occur once. A report check can pass while quality flags remain open.

## Review criteria set before seeing results

- Investigate all warnings and failures in context. Record coverage, GC, base composition, ambiguous bases, duplication, overrepresented sequences, read-end quality and adapters for every library, then compare within and across groups. Look for outlier profiles and treatment-confounded technical differences. SRA header formatting may preclude tile QC. Mark absent metrics unavailable.
- Inspect cumulative adapter signal above 5% or an overrepresented adapter match. Confirm the sequence and position before proposing trimming. Review sustained terminal quality decline (provisional trigger: median below Q20 over the last five cycles) against other libraries, quartiles and ambiguous bases. These are review triggers only. A 50 bp read loses 20% of its length when ten bases are removed.
- Keep untrimmed reads by default. Any confirmed artifact needs a documented uniform rule and a comparison of retained lengths, lost reads, QC and downstream assignment. High duplication can reflect abundant RNA. No automatic deduplication, trimming or sample exclusion. No inference about treatment effects here.
- Follow the [prespecified eligibility and exclusion criteria](statistical-analysis-plan.md#eligibility-and-exclusions) for persistent failures and biological identity issues. Document evidence and impact before exclusion. Review the design if fewer than three credible units remain in any group.

[FastQC adapter documentation](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/3%20Analysis%20Modules/10%20Adapter%20Content.html) | [MultiQC FastQC module](https://docs.seqera.io/multiqc/modules/fastqc/)

## Initial batch review, 25 December 2026

The Ubuntu log for commit 26270a9 showed 15 new FastQC tasks, one cached pilot and one successful MultiQC task. All 16 reports matched the expected depth and length. All libraries passed eight modules including per-base quality, per-sequence quality, adapters and overrepresented sequences. All failed per-base composition. Tile quality failed for replicate labels 1 and 2 and warned for labels 3 and 4 within each of the four groups. Replicate labels alone do not establish technical batches or pairing. Duplication failed for SRR6127402 and SRR6127403 (HCI-2509, 24 h) and warned for the remaining 14. These categories cannot establish the magnitude or cause of a difference. The quantitative review retained all libraries and documented a crossed sequencing lane term after the full header check.

The separate synthetic smoke run flagged both quality modules. The original fixture used only high ASCII scores compatible with more than one quality encoding. A revised fixture adds a small number of unambiguous Phred+33 characters. The revised fixture passed the live FastQC smoke rerun in Ubuntu. Neither fixture enters the batch.
