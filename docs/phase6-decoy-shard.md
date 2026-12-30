# Phase 6C | First compact-decoy shard

The measured peak of MashMap 3 on chr22 was 3.80 GiB with only chromosome-local queries. The [Salmon 1.12 manual](https://salmon.readthedocs.io/en/stable/salmon.html#preparing-transcriptome-indices-mapping-based-mode) describes MashMap 2 as a compact decoy construction method. The [MashMap project](https://github.com/marbl/MashMap#MashMap3-important-changes) notes the higher sketch sampling rate and RAM use of version 3. The next pilot tested the original [MashMap 2.0](https://github.com/marbl/MashMap/tree/v2.0) method under a fixed CPU and memory envelope.

## Calibration paused on 26 December 2026

The [first batch report](../metadata/reference/chr22_batch01.json) records 16,384 of 582,422 eligible queries checked (2.81%) at revision `4d2e899`. The mapper finished successfully in 1,014.86 seconds with 1,071,525,888 bytes of peak memory (1.00 GiB). The next batch did not start because the remaining time was below the safety margin.

MashMap reported a candidate match for 16,262 queries (99.26%) and wrote 68,741 records. That percentage describes reference transcripts searched against masked chr22. It cannot predict the mapping rate of study reads. The high match frequency motivated an exact sequence overlap check.

At the same cost per transcript, the full chromosome would require about 10 hours of mapping. A single batch in FASTA order may differ substantially from later batches. The earlier chromosome-local pilot used a different mapper version and query set, so its runtime cannot serve as a direct speed comparison. The first checkpoint provided the common input for the subsequent comparison.

### Read-only check of the first batch

Run `python3 tests/test_audit_chr22.py` and `python3 scripts/audit_chr22.py` from the repository root with the first checkpoint available. This verifies the input and checkpoint hashes, reconstructs the original masked chr22 and first query batch, and splits spans at masked bases as in decoy extraction.

For each of 16,384 transcripts, the audit checked for an exact match to a retained candidate segment on either strand. Each transcript counted at most once per length. The two lengths were 23 bases for the [Salmon seed](https://salmon.readthedocs.io/en/stable/salmon.html) and 50 bases for a full read. The second test is stricter. Neither test runs Salmon. This measures sequence sharing, including repeats, within the pooled candidate regions. The merged checkpoint lacks individual query-to-region associations, so this cannot verify individual MashMap hits, estimate false positives or predict study read assignment.

### Observed sequence sharing, 26 December 2026

The [WSL audit](../metadata/reference/chr22_overlap.json) took 37.66 seconds at `ec9a839`. The 9,506 merged spans contained 10,298 usable pieces totalling 6,504,809 bases after splitting at ambiguous or masked bases and removing pieces shorter than 23 bases.

| Exact sequence shared anywhere in these pieces | Transcripts out of 16,384 | Fraction |
|---|---:|---:|
| At least 23 consecutive bases | 6,518 | 39.78% |
| At least 50 consecutive bases | 2,897 | 17.68% |

The second set is a subset of the first. The [MashMap](https://github.com/marbl/MashMap) candidate search estimates similarity over longer regions and can tolerate differences throughout an alignment. Even a high-identity alignment can lack an uninterrupted 50-base match. Conversely, a repeated 23-base sequence can occur outside a transcript's own reported alignment. These fractions do not measure error rates.

The search stopped after the first of 36 planned batches. The [paired pilot](phase6-alignment-comparison.md) compared explicit alignments on the same inputs. Its results informed the [expanded chromosome 22 screen](phase6-scale.md).

## Reproduction

These commands reproduce or resume the calibration in WSL with the verified GENCODE reference and Docker available.

```bash
python3 tests/test_decoy_shard.py
python3 tests/test_decoy_batches.py
python3 scripts/decoy_shard.py
```

The digest-pinned MashMap 2.0 BioContainer uses no networking, four CPUs and at most 8 GiB of RAM, with no additional swap. Its map output is bounded by the shell file-size limit. Each launch allows 20 minutes for the chromosome search, excluding initial verification, controls, reuse of earlier batches and final processing. All steps run sequentially. The Windows backing volume must retain at least 30 GiB free with the existing 6 GiB working allowance. Do not start another heavy job concurrently.

First repeat the small synthetic search as a diagnostic, then run the positive control with an additional independent 65,536-base synthetic background contig (seed 2509). Both use 80% identity, segment length 500 and map filtering. The pinned Salmon 1.12.0 image, locale setup, seed length 23 and duplicate handling are unchanged. Require successful synthetic assignment before using the candidate on the human reference.

### Why the synthetic reference includes background

The original 8,113-byte reference at revision 13dc7bf returned no mappings with exit code zero. MashMap 2 [uses reference file size](https://github.com/marbl/MashMap/blob/v2.0/src/map/include/commonFunc.hpp) to [choose its sketch window](https://github.com/marbl/MashMap/blob/v2.0/src/map/include/map_stats.hpp). For this tiny input, the expected window is 500 k-mers. Each 500-base segment contains just 485 overlapping 16-mers. A window of 500 cannot fit. The retry records the actual settings for both input sizes to test this explanation. The unmodified small search is diagnostic only.

The four query sequences and the original 8,000-base positive target remain unchanged. The additional contig changes the reference size used for sketching. Only forward matches from `similar1` to `test_region` qualify, with at least 1,000 bases of contiguous span required. Any background or unrelated query hit stops the run. Background is excluded from the Salmon index. The original 16,000-read acceptance checks still apply. The software checks the effective window and the numbers of eligible and total queries before accepting results from the positive control or chr22.

### Chromosome 22

At `c93a542` the diagnostic selected a 500-k-mer window and mapped 0/4 queries. Adding the synthetic background reduced the window to 10 and recovered the one expected match. Salmon passed the control. The subsequent chr22 run reached 1,200 seconds with 6.6 MiB of mappings. The wrapper requested [Docker stop](https://docs.docker.com/reference/cli/docker/container/stop/) with a ten-second grace period and recorded exit 137 after 1,210.38 seconds. Peak memory and the number of completed queries are unknown. Partial mapping bytes cannot establish progress through the transcript list.

The retry reads the verified FASTA in the order of the transcript-to-gene table and checks every identifier and length. Of 646,577 models, 582,422 contain at least 500 bases (1,423,014,122 eligible bases). Keep all models for later expression analysis. Search complete eligible transcripts from all chromosomes against the same masked chr22 in 36 sequential batches of up to 16,384. Only the query list changes between searches. The [map filter](https://github.com/marbl/MashMap/blob/v2.0/src/map/include/computeMap.hpp) operates on individual queries. No study FASTQ is opened.

```mermaid
flowchart TD
    A["Verify genome, transcripts and controls"] --> B["Mask annotated exons on chromosome 22"]
    B --> C{"Saved batch?"}
    C -->|Yes| D["Check input hashes, settings and intervals"]
    C -->|No| E{"Time left for another batch?"}
    E -->|No| F["Pause and keep verified batches"]
    E -->|Yes| G["Map whole transcripts to masked chr22"]
    G --> H["Check counts and coordinates, then save"]
    D --> I{"All 582,422 queries checked?"}
    H --> I
    I -->|No| C
    I -->|Yes| J["Merge spans and split at masked bases"]
    J --> K["Publish chr22 candidates for review"]
```

Checkpoints in `../references/gencode_v50/compact_decoy_v2/chr22_checkpoints/` contain merged intervals and run evidence. Each checksum covers the recipe, source hashes, mask, query batch, measurements and intervals. An inconsistent checkpoint stops the run. Only a completed and validated batch is saved. The script reserves at least 90 seconds or 1.5 times the longest new batch duration before starting another batch. A `PAUSED` message means repeat the same command. An unexpected timeout can lose the current batch. Earlier checkpoints survive. Repeated launches increase cumulative runtime. Review the final report before extrapolating beyond this chromosome.

The pinned [MashMap 2.0 code](https://github.com/marbl/MashMap/blob/v2.0/src/map/include/computeMap.hpp) outputs a ten-column format with zero-based inclusive target endpoints. Convert the target end to an exclusive end before taking sequences. Merge overlapping or adjacent spans using a coverage bitmap. Split those intervals at masked or ambiguous bases and retain contiguous ACGT regions at least as long as k=23. This prevents artificial junctions and random nucleotide substitution in the extracted decoys. Record each region's original coordinates and extract each separately. These are candidate decoys from only one chromosome. Independent chromosome searches can retain matches that a global best-mapping filter would discard, and the 500-base approximate search may miss short homologous genomic regions. Full-genome decoys would be more comprehensive.

A run that completes all 36 batches would write a shard to `../references/gencode_v50/compact_decoy_v2/chr22/` with `decoys.fa.gz`, `intervals.tsv` and `report.json`. The report would include source hashes, software settings, synthetic assignments, memory and elapsed time. The study retained only the first batch checkpoint from this search. Reruns verify and reuse a completed shard. Work products from only the current temporary folder are removed after the run. Logs and failure reports remain under `../work/decoy_shard/`. A single chromosome is insufficient for study quantification. The [final reference](phase6-index.md) used candidates from across the primary assembly.
