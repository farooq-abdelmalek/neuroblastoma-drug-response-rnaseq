# Phase 6 | Compact genomic candidates

## Completed assembly, 27 December 2026

The [final search report](../metadata/reference/genome_candidates.json) at `3613eba` covers 194 contigs across 25 groups. The extended filter retained 90,834 merged intervals spanning 103,166,089 bases. The FASTA occupies 107,296,697 bytes. The [index audit](phase6-index.md#verified-build-27-december-2026) accounted for 731 intervals identical to earlier decoys and 18 identical to transcripts, leaving 90,085 indexed decoys.

![Candidate sequence in millions of bases and peak mapper memory by chromosome group](figures/genome-candidates.png)

The sum of mapper times across the 250 batches was 3,151.91 seconds, including the two earlier searches reused here. This excludes validation and setup. Peak mapper memory was 3.05 GiB on chromosome 2. The [Salmon index build](phase6-index.md) has a separate memory profile. No biological sample was quantified.

## Chromosome 1 result

The [archived run](../metadata/reference/chr1_candidates.json) at `2a8b760` covered 646,475 transcripts at least 50 bases long in ten batches. The mapper ran for 141.51 seconds in total. The report spans 204.61 seconds including masking and validation. Peak container usage was 3,222,806,528 bytes (3.00 GiB) under a 6 GiB limit. The strict filter retained 4,140 intervals (5,931,380 bases). Extended retained 6,183 intervals (6,742,886 bases). These measurements concern candidate discovery only. The earlier [Salmon build](phase6-capacity.md) reached the full 8 GiB limit.

## Working recipe

The candidate FASTA used the [extended filter](phase6-scale.md). The strict version retained fewer regions and had 219 more genomic errors at the same transcript retention on the chromosome 22 panel. The original pilot union performed better on genomic errors, but only its first MashMap batch was tractable within a single search window. This is a project-specific partial reference. The [Salmon manual](https://salmon.readthedocs.io/en/stable/salmon.html) describes approaches to decoys. Its full genome option and its MashMap-based approach differ from this method.

Mask annotated exons on the verified primary assembly. Run [minimap2](https://lh3.github.io/minimap2/minimap2.html) 2.28 with the same asm20 settings, transcript order and ten whole-transcript batches as the pilots. On each strand, require an alignment span of at least 50 bases on each sequence, at least 80% matching alignment columns and at least 23 consecutive identities. Reject alignments with ambiguous sequence. Masking, seeding, alignment scoring and secondary-hit limits can miss valid matches. Searching separate reference groups also changes the set of competing alignments.

The search processed chromosomes 1–22, X and Y individually. It grouped the remaining 170 records, including chrM, in one search with separate FASTA records. A one-base gap between records in the Python coverage array prevents adjacent intervals on different contigs from merging. No artificial sequence enters minimap2 or the FASTA. Names record source contig and zero-based, end-exclusive coordinates. Checkpoints retained both interval sets so the filters could be compared on the same searches. Only the extended intervals entered the FASTA. Keeping all sequences until indexing allowed duplicate assignments to be checked against the Salmon log.

## Run and resume

From the repository in Ubuntu with the pinned image already present, run

```bash
python3 -u scripts/genome_candidates.py --reuse-pilots
```

The existing project requires the exact chromosome 1 and 22 checkpoint digests. For an independent build from the same reference without those checkpoints, omit `--reuse-pilots`. The two pilot results must still match the archived interval statistics. Stop on any mismatch.

- Run one container at a time with four CPUs, 6 GiB, no extra swap and no network. Reserve 30 GiB of host storage. Check for 36 GiB free before launch and before each group, and 35 GiB before each new mapper batch.
- Allow 20 minutes for new discovery per invocation. Setup, validation, checkpoint replay and finishing a batch can add time. Each mapper call has a five-minute maximum. A normal pause saves progress. Repeat the command until the completion message. Inspect any error before resuming.
- Under `../references/gencode_v50/compact_decoy_v2/`, the `mm2_*_v1` directories hold batch intervals. The `expanded_v1` directory holds per-group FASTAs, digests and metrics. Recheck completed groups on every launch. Assemble `expanded_v1/extended.fa` only after all 194 contigs have been accounted for. The output order is numeric chromosome order, X, Y, then other records in original order.
- Inspect the JSON in `../work/genome_candidates/` for the total sequence volume, assembled hash, resource use and group evidence. The script ends before indexing. The candidate FASTA contains genomic sequences only. No sample data enter this step.
