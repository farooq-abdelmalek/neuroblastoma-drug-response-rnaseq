# Phase 10 | Sensitivity of the HCI-2509 response

The [statistical plan](statistical-analysis-plan.md) fixes two checks. Both retain the [Phase 9 results](phase9-review.md) as the primary analysis. The checks use the interaction and the 4 h and 24 h drug effects on the original log2 scale. Pathway analysis remains separate.

## A / Does one library drive a result?

From a clean Ubuntu checkout with Docker Desktop running, supply the original Phase 8 and Phase 9 directories. Replace the paths below with the verified run directories on your machine.

```bash
bash scripts/omission.sh /path/to/gene_qc/run.directory /path/to/differential/run.directory
```

The [wrapper](../scripts/omission.sh) uses the original pinned DESeq2 1.50.2 image and Nextflow 26.04.9. The original model inputs and results must match their saved hashes. The preflight requires 38 GiB free in WSL and on the backing C drive, including a 30 GiB reserve. Only one omission runs at a time, with up to 4 CPUs, 8 GiB and 20 minutes per task. Keep the work directory for cache reuse. No FASTQ files are needed for part A.

1. Exercise the omission code with simulated counts, including a gene whose sole positive sample is removed.
2. Rebuild the 16-library model. Compare all three contrast estimates, uncertainties, test statistics, raw p-values, adjusted decisions and gene identities against the original results before running omissions.
3. For each of the 16 omissions, construct a fresh dataset from the remaining 15 libraries using the rounded counts and matching average transcript lengths. Recalculate [length-adjusted normalization factors](https://rdrr.io/bioc/DESeq2/man/estimateSizeFactors.html), dispersions and coefficients. Every subset retains all four time-by-drug groups and both lanes. The design has rank five and 10 residual degrees of freedom.
4. Retain all 17,845 IDs in every table. Set all-zero rows aside during fitting and restore them with an explicit reason. Retry failed Wald convergence with 1,000 iterations. Report unresolved failures. Keep automatic count replacement off. No identical design row occurs three times, so automatic Cook’s screening has no eligible rows.
5. Check the three contrast identities, standard errors, Wald probabilities, pointwise intervals and BH adjustments. Apply independent filtering again for the primary test and keep the original pooled secondary denominator of 35,690. Never promote a discovery based on an omission.

### Which estimates are comparable?

The [audit](../scripts/check_omission.py) checks empty groups against the original normalized counts after removing the omitted column. Compare all shared informative estimates, including ones whose adjusted p-value is missing solely because of independent filtering. If both arms at a time have zero counts, the corresponding time effect and the interaction are uninformative. If one arm is empty, the modeled contrast remains in the table with the empty group flagged.

For each contrast, record the range, maximum absolute shift from the full model, responsible library, strict sign reversals and missing comparisons. A zero estimate has no direction. For each omitted library, compute Spearman correlation with average ranks for ties. Summarize the 6,294 original interaction discoveries separately. A reversal can be very small, and a high overall correlation can hide an unstable individual gene. These are descriptive diagnostics with overlapping samples.

### Checks before fitting

Of 17,845 retained genes, 635 have positive counts in only one library. None is a Phase 9 interaction discovery. Among the 6,294 discoveries, only H3C15 (ENSG00000203852.4) loses all counts at one time point after a single omission. Its only positive 4 h count is in SRR6127397. This observation follows from the original counts alone. The planned KLF5 check instead concerns the influence of SRR6127400 at 24 h. Neither observation warrants removing a library.

### Outputs

The wrapper creates a fresh directory under `../results/GSE104526/omissions/`. Each run folder names the omitted sample. The three stability TSVs, per-fit results, normalization records, software versions, trace and summary are included in `review.zip`. Only a reconciled run produces that archive. Use the per-fit status and empty-group columns to distinguish a failed fit, an all-zero gene, an uninformative comparison and a filtered decision. The aggregated unavailable count includes the first three cases. Original effect availability is shown in the baseline column.

### Phase 10A results

The full model reproduced Phase 9. The 16 refits had no unresolved convergence failures. Among the 6,294 original interaction discoveries, 6,292 (99.97%) kept the same sign in all 16 fits. A smaller group of 5,272 (83.76%) met the adjusted P threshold of 0.05 in every fit. Losing a discovery call can reflect lower precision, renewed filtering or a change in the estimate. These overlapping fits cannot serve as independent replication or define a new discovery list.

![Omission checks and KLF5](figures/omission-stability.png)

- **KLF5** stayed negative. Removing SRR6127400 moved the log2 interaction from −2.296 to −0.372 (adjusted P = 0.542 in that refit). Treat the magnitude as sensitive to one observation. Retain the library.
- **ENSG00000196826.7** reversed from −21.136 to +0.090 without SRR6127399. Both treated groups then had zero counts and the standard error was 6.04. A weak estimate near zero gives little support for a positive interaction.
- **H3C15** lacked a comparable interaction without SRR6127397 because both 4 h groups then had zero counts.

The [archive](../metadata/omission/) contains one compressed stability table per contrast, the original receipt and the number of genes called in 0 through 16 refits. The [review script](../scripts/review_omission.py) checks the original export with `python3 scripts/review_omission.py /path/to/review.zip`. Rebuilding from a new workflow execution creates a new receipt with its own timestamps and hashes.

## B and C / How much does assumed fragment length matter?

All 16 primary runs used the [Salmon single-end prior](https://salmon.readthedocs.io/en/stable/salmon.html#fldmean) with mean 150 bp and SD 20 bp. The planned alternatives are 140 and 190 bp, both at SD 20 bp. Keep the same FASTQs, index, image, mapping options, annotation and processing order. Reimport the two sets of estimates, recalculate effective lengths and fit the same model. Keep the original gene IDs for comparison, reporting gains, losses and unavailable estimates explicitly.

The primary Salmon tasks took 11,794.94 seconds in total. At that rate the 32 alternative quantifications would take about 6 h 33 min before validation, import and fitting. This is a projection. The omission command does not start those jobs. Keep the raw reads, reference index and primary results.

### Optional timing trial before full runs

Run `python3 scripts/benchmark_threads.py /path/to/new-report.json` in Ubuntu with the Phase 7 environment. The trial verifies the source FASTQ, transcript map and index, then compresses the first 2,000,000 reads of SRR6127388 once. It uses this same subset with a 140 bp mean and 20 bp SD in four sequential containers. Both the [Docker CPU quota](https://docs.docker.com/engine/containers/resource_constraints/#cpu) and [Salmon thread count](https://salmon.readthedocs.io/en/stable/salmon.html#using-salmon) follow the order 4, 8, 8, 4. Each trial has an 8 GiB limit and 360 seconds. Input mounts are read-only. Temporary outputs are discarded after checking read accounting, library type and transcript estimates.

Compare both pairs and divide total four-thread seconds by total eight-thread seconds for the speedup. CPU usage divided by elapsed time estimates the mean number of logical CPUs used. Inspect read totals, peak memory and whether both pairs agree. Index loading and output writing take a larger share of a short trial. Confirm throughput on the first complete alternative library before extrapolating. The prefix is for timing only. Production defaults stay unchanged.
