# Phase 6C | Known-origin read validation

The [timing comparison](phase6-alignment-comparison.md) identified different candidate regions on masked chromosome 22. The question here is whether the choice changes how often Salmon maps a simulated genomic read to a transcript or fails to retain a simulated transcript read.

## Results on 26 December 2026

The [archived WSL run](../metadata/reference/chr22_challenge.json) at `fd64d6f` reconciled 65,536 simulated reads per arm. Run `python3 scripts/challenge_results.py` to verify the totals and reproduce the distinct-template counts.

![Genomic error rates and transcript retention by simulated source, substitution and reference strategy.](figures/decoy-validation.png)

The combined reference had the lowest or joint-lowest genomic error count in all eight distinct-template comparisons. Among clean reads unique to MashMap regions, adding MashMap to minimap2 removed 614 transcript mappings out of 4,052 reads. Among clean reads unique to minimap2 regions, adding minimap2 to MashMap removed 975 out of 3,784. Even outside both sets, 157 of 4,075 clean genomic reads mapped to a transcript with the combined reference. The combined set does not catch all errors.

All four strategies retained 16,325 of 16,325 distinct clean transcript controls. With one substitution, the combined set retained 16,319. One read failed in all four arms and five additional reads were lost relative to baseline. This endpoint checks mapping to any transcript, not the correct gene.

An additional 831 genomic and 59 transcript templates were identical across source classes. All 890 clean ambiguous reads mapped to transcripts in every arm. Their outcomes and those of their altered partners remain in the archived report, separate from the figure. The simulation deliberately oversampled small genomic regions. It cannot provide an overall error rate for the 16 study libraries.

The combined set added 31,480 bases to the 6,504,809 usable MashMap bases. Generating MashMap candidates was costly, so the union served as a benchmark and the 36-batch search stopped after one batch. The [capacity test](phase6-capacity.md) then indexed all primary transcripts with these pilot decoys and reached the 8 GiB limit. The benchmark measured simulated read assignments only.

## Run

Use the WSL checkout, the saved first MashMap batch, verified references and locally cached minimap2 and Salmon images. The pilot opens no study FASTQs. It verifies the first batch and repeats the short minimap2 call because that comparison saved summary metrics only. Require agreement with the archived input hashes and alignment counts, spans and overlap before proceeding.

```bash
python3 tests/test_validate_decoys.py
python3 -u scripts/validate_decoys.py
```

The script requires at least 36 GiB free on the Windows backing drive and WSL volume. Containers run sequentially without network access. The minimap2 repeat has 4 CPUs, 8 GiB and a 300-second timeout. Each Salmon container has 2 CPUs and 4 GiB. Temporary indexes, simulated reads and alignments are removed after use. Summary JSON files stay under `../work/decoy_validation/`.

## Prespecified comparison

All four indexes use the same 16,384 eligible transcripts from the first batch. Use the same Salmon version, seed length 23, duplicate retention, single-end unstranded mode and fragment length assumptions (150 bp mean and 20 bp SD). No gene-level inference is made here.

| Arm | Additional decoys |
|---|---|
| baseline | None |
| mashmap | Usable MashMap 2 intervals |
| minimap | Passing minimap2 intervals with an exact 23-base run |
| union | Contiguous coverage of either set on the same chromosome |

Split regions at ambiguous or masked bases and exclude pieces shorter than 23 bases. Never join distinct genomic positions. Report the input and indexed decoy counts separately.

## Test panel

- Fix seed 104526. Sample up to 4,096 distinct 50-base start positions without replacement in each of four genomic strata. Every window must lie entirely in a MashMap-only region, a minimap2-only region, the intersection, or unmasked sequence outside both sets. This last stratum provides a background check.
- Include one randomly positioned 50-base window per transcript with a valid window. Exclude windows containing ambiguous bases. Choose a strand at random. Pair each template with a version carrying one random base substitution. Use identical high quality scores for both. The substitution is a stress test, not an estimated sequencing error rate.
- Mark an original template ambiguous if either orientation occurs exactly in the opposite source class, using all pilot transcripts and the full masked chromosome. Keep that label for its altered partner. Analyze those templates separately. Other transcripts or genomic loci outside this pilot can still contain the sequence.
- Use identical shuffled FASTQ bytes in every arm. Store hashes of the panel, sampling provenance and reference inputs. The simulated reads were never used to choose alignments. Their source regions were deliberately stratified by the candidate sets, so this is a targeted comparison on the same reference, not independent genome-wide validation.

## Scoring and decision

Use [Salmon single-end unmapped names](https://salmon.readthedocs.io/en/stable/salmon.html#writeunmappednames) to distinguish decoy assignments (`d`) from unmapped reads (`u`). Infer transcript mappings (`t`) only after checking unique read IDs, total reads, transcript mappings and decoy counts against Salmon metadata. Require the exact transcript ID set in every quantification file.

For each source, substitution and ambiguity class, the JSON counts paired outcomes in the recorded arm order. For example, `tdtd` means a transcript mapping in baseline and minimap, and a decoy assignment in mashmap and union.

For distinct genomic templates, report the fraction mapped to any transcript, lower preferred. For distinct transcript templates, report the fraction retained on any transcript, higher preferred. This does not establish assignment to the correct isoform or gene. Examine paired gains and losses against baseline and between candidates, keeping clean and altered reads separate. Avoid pooling strata into a single accuracy measure. Overlapping windows and related isoforms are dependent.

The comparison favored fewer genomic reads assigned to transcripts while preserving transcript retention. Where methods differed across strata, the combined set provided a benchmark for assessing the trade-off and its computational cost. The checks verify read accounting. This panel cannot establish full-genome sensitivity or biological results.
