# Phase 7 | Primary quantification review

All 16 libraries entered [gene-level quality control](phase8-review.md) with the prespecified lane adjustment. The review examined sample distances, expression concentration and normalization before any gene-level treatment tests.

## Read accounting

The [archived summary](../metadata/quantification/primary.json) includes the pilot at `53ea962` and 15 additional libraries at `3653d1d`. Each library used the same reference, automatic strand inference and assumed fragment mean of 150 bp with SD 20 bp. The [per-library table](../metadata/quantification/primary_qc.tsv) joins these records to [raw QC](phase5-review.md) and the study design.

| Salmon outcome | Reads | Share of all reads |
|---|---:|---:|
| Mapped to transcripts | 316,130,867 | 92.93% |
| Genomic decoy | 809,383 | 0.24% |
| Remaining unassigned | 23,254,063 | 6.84% |
| Total | 340,194,313 | 100% |

Percentages are rounded independently. The pooled rate weights libraries by read count. Individual rates ranged from 91.51% to 93.79%. The mean of the eight library percentages was 92.53% on lane 1 and 93.30% on lane 2. A lane association can include other processing differences. Retain the [planned model](statistical-analysis-plan.md) with the lane term specified in [Phase 5](phase5-review.md).

All libraries were called unstranded. Forward orientation accounted for 49.98–50.41% of orientation counts. All assigned fragments were compatible with that format. A fragment may contribute multiple orientations. Compatibility and mapping rate cannot establish unique transcript assignment. See the [Salmon definitions](https://salmon.readthedocs.io/en/stable/file_formats.html).

![Salmon mapping, decoy, strand balance, duplication and expression concentration by library](figures/quantification-qc.png)

## Follow-up on duplication

SRR6127402 and SRR6127403 had the largest FastQC duplication estimates (51.37% and 51.85%). They mapped at 93.44% and 93.79%, with 19.04% and 19.44% of estimated fragments in their respective top 100 transcripts. The other two HCI-2509 libraries at 24 h, on lane 1, also showed concentration (18.82% and 19.96%). The 12 remaining libraries ranged from 15.10% to 16.54%.

The top 100 IDs are selected separately within each library. These shares do not imply that the same transcripts contributed across samples. All four 24 h treated libraries also had fewer nonzero transcript estimates (91,668–94,502) than the remaining libraries (97,996–115,684). All 646,577 targets were present in every file. Depth, library complexity and RNA composition can affect the number of positive estimates. This pattern prompted a review of gene-level distributions, sample distances and size factors. It cannot distinguish biological changes from amplification or other technical effects. Neither library was excluded or deduplicated. A time-dependent response requires a formal interaction test.

## Resources and reproducibility

The 15 new tasks ran sequentially with four threads and an 8 GiB container limit. Their summed recorded container time was 10,953.51 seconds (3 h 02 min 34 s). The UTC interval from the first new task starting to the last finishing was 3 h 33 min 48 s. These clocks differ most for SRR6127389 and SRR6127403. The logs do not establish why. Peak container memory across all libraries was 3.54 GiB. The primary output directory occupied 509 MiB. The primary run used four threads throughout. The later [four- versus eight-thread trial](phase10-sensitivity.md#thread-comparison) used only a subset of one library at 140 bp and cannot establish the speedup for this batch.

- Run `python3 scripts/review_quant.py` for the archived report, recipe, design and QC table checks. The archived reports summarize one library per run. Original per-library metadata remain in WSL.
- Run `python3 scripts/review_quant.py --local` to recheck the 64 hashed files, re-read each quantification table, compare every ID and length with the frozen map and recompute the concentration measurements. This uses the original revisions and neither launches Docker nor schedules new quantification.
- Regenerate Figure 09 with `python3 scripts/plot_quant.py`. The [batch runner](phase7-batch.md) checks the original Git revision on resume. Use the review command for the finished batch at later revisions.
- Repeating the primary quantification requires the original FASTQs, reference index, transcript map and verified pilot. The [gene import](phase8-gene-qc.md) checks the primary outputs. The [140 and 190 bp sensitivity analyses](phase10-sensitivity.md#compare-gene-level-effects) used separate quantification directories and compared both refits with the primary 150 bp results.
