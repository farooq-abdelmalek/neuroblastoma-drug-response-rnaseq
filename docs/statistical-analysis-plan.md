# Time-dependent transcriptional response to HCI-2509 in NGP neuroblastoma cells

**Project 01 / Phase 2 • GSE104526 • Statistical analysis plan v1.0, proposed**

Farouk Abdelmalek • 23 December 2026

## 1. Does the response to HCI-2509 change between 4 and 24 hours?

In MYCN-amplified NGP neuroblastoma cells, which protein-coding genes show a change in the drug-versus-vehicle expression ratio across the two harvest times?

### Why compare two drug effects?

Gupta and colleagues studied HCI-2509 in neuroblastoma and reported expression changes involving p53, MYCN and cell-cycle programs. The GEO deposit lists two time-specific DESeq2 tables. Changes during culture can occur in both arms. Comparing treated cells at the two times alone would mix these background changes with the response to exposure. [1, 2]

| Harvest | DMSO vehicle | 3 µM HCI-2509 | Comparison |
|---|---|---|---|
| 4 hours | 4 samples | 4 samples | Drug vs DMSO |
| 24 hours | 4 samples | 4 samples | Drug vs DMSO |

> **Primary comparison**
>
> Subtract the 4-hour drug effect from the 24-hour drug effect on the log₂ scale. This direct test of the interaction is the single extension to the published time-specific comparisons.

### Hypotheses and scope

For each gene, the null hypothesis is that its drug-to-vehicle ratio is the same at both times. The two-sided alternative allows a stronger response, attenuation or reversal. We expect some early responses to evolve as cells adapt to exposure, but impose no direction on individual genes.

Two secondary questions describe the magnitude and direction of the drug effect at each harvest. An exploratory pathway analysis asks whether the interaction ranks concentrate in transcriptional regulation by TP53 or G2/M checkpoint processes. These themes come from prior work. They are not independent predictions. [2, 15]

### What the comparison can establish

The target is relative RNA abundance in one cultured cell line. HCI-2509 is also called SP-2509. An LSD1-independent effect in Ewing sarcoma cautions against attributing every response in NGP cells to LSD1. This design cannot establish target mediation, p53 dependence, drug resistance or benefit in patients. [3, 4]

*Status  /  Dataset approved. Analysis plan proposed before reanalysis. The original paper and metadata were reviewed. Neither deposited expression table was opened.*

## 2. Which samples count?

The intended experimental unit is an independently exposed culture well harvested once. The authors report four biological replicates per group. The public records cannot establish that all culture starts were independent. [1, 2, 5]

### Verified sample allocation

| Time | Exposure | GEO sample accessions | Spots, M |
|---|---|---|---|
| 4 h | DMSO | GSM2802852, GSM2802853, GSM2802855, GSM2802856 | 80.64 |
| 4 h | HCI-2509 | GSM2802847, GSM2802854, GSM2802857, GSM2802858 | 88.16 |
| 24 h | DMSO | GSM2802849, GSM2802850, GSM2802859, GSM2802860 | 89.34 |
| 24 h | HCI-2509 | GSM2802848, GSM2802851, GSM2802861, GSM2802862 | 82.05 |

*Group totals in millions of archived single-end spots. The design file retains full GSM, BioSample, experiment and run IDs. Each sample has one run. The two harvests are treated as separate wells.*

### Eligibility and exclusions

Include every listed NGP sample with the specified exposure, time and a valid library. Check the original file identity and checksum after acquisition. Retry a failed transfer before considering loss. If another run of the same library appears, reconcile its origin and combine verified technical runs at library level. Never count them as separate treatment units.

Exclude only after documenting an irrecoverable identity conflict, duplicate biological material, unusable library or failed quantification that persists after technical review. A failed transfer alone is an acquisition problem. Flag unusual samples for investigation, retain them when the evidence is inconclusive, and never exclude for weak effects or unexpected clustering.

### What would change the design?

Plate layout, passage, shared starts, allocation and extraction batches remain unknown. Do not pair matching suffixes or use accession order as a batch. If records establish crossed blocks, add the documented block as a fixed term before testing. Recheck rank, residual degrees of freedom and estimability. Record the change before viewing gene statistics.

> **Stop for review**
>
> Reopen the design if independent exposure is contradicted, any group falls below three credible units, or a batch is inseparable from the interaction. Three is a review boundary for outlier diagnostics, never a power guarantee. With any loss, document the revised design and precision before fitting. [7]

## 3. How to estimate the change

Use one negative-binomial model per gene with a categorical time factor and a drug factor. The reference group is DMSO at 4 hours. Both time-specific estimates come from the same model. [6, 7]

`~ time * drug     =     ~ time + drug + time:drug`

For sample i and gene g, let T = 1 at 24 h and D = 1 under HCI-2509. The expected count is μ = s × q. The factor s includes normalization and effective length, and q is relative abundance. Dispersion α is gene-specific. The variance is μ + αμ².

**log₂(q) = β₀ + β<sub>T</sub> × T + β<sub>D</sub> × D + β<sub>I</sub> × (T × D)**

| Design row, repeated 4 times | Intercept | T | D | T × D |
|---|---|---|---|---|
| 4 h  /  DMSO | 1 | 0 | 0 | 0 |
| 4 h  /  HCI-2509 | 1 | 0 | 1 | 0 |
| 24 h  /  DMSO | 1 | 1 | 0 | 0 |
| 24 h  /  HCI-2509 | 1 | 1 | 1 | 1 |

*The unblocked 16 × 4 design has rank 4 and 12 residual degrees of freedom. This rank check addresses the recorded factors only. β<sub>T</sub> describes change in the vehicle arm.*

### Planned effects in coefficient order

| Effect | Weights | Estimate | Null hypothesis |
|---|---|---|---|
| Primary interaction | (0, 0, 0, 1) | β<sub>I</sub> | β<sub>I</sub> = 0 |
| Drug effect at 4 h | (0, 0, 1, 0) | β<sub>D</sub> | β<sub>D</sub> = 0 |
| Drug effect at 24 h | (0, 0, 1, 1) | β<sub>D</sub> + β<sub>I</sub> | β<sub>D</sub> + β<sub>I</sub> = 0 |

Define Rₜ as the drug-to-vehicle ratio of fitted abundances at harvest t. Then β<sub>I</sub> = log₂(R₂₄ / R₄). A value of +1 means that this ratio doubles. This can occur when expression is suppressed at both times and suppression weakens.

> **Precision cost**
>
> With four independent observations per group and a common log-scale SD of σ, an illustrative standard error is 0.71σ for one drug effect and 1.00σ for the interaction. That is a 41% increase. Actual precision depends on the counts and dispersion of each gene.

## 4. From reads to gene counts

The libraries used poly(A) selection, TruSeq RNA v2 and 50 cycles of single-end sequencing on a HiSeq 2500. Short reads support a gene-level question. Shared sequence and unknown fragment lengths limit transcript-specific interpretation. [1, 2, 8]

### Read and library checks

In Phase 4, recheck all identifier links, bytes and ENA MD5 values against the downloaded files. Keep the originals unchanged. Run a small technical smoke test followed by one complete library to measure resource use before scaling. Exclude smoke-test output from biological analysis.

Inspect FastQC and MultiQC profiles for base quality, lengths, GC, adapters, overrepresented sequences and duplication. Start with untrimmed reads. Trim only a corroborated technical sequence or quality artifact using one documented rule across groups. Recheck retained lengths, lost reads and assignment. Duplication alone can reflect abundant transcripts.

### Reference and quantification

Use GENCODE human release 50 on GRCh38, the comprehensive primary assembly GTF and the matching subset of transcript FASTA records. The supplied transcript FASTA covers additional regions. Match versioned transcript IDs to the GTF, verify lengths, preserve gene biotypes and fail on ambiguous assignments or unexplained losses. [9]

Plan Salmon selective alignment with a compact decoy-aware index compatible with the resource ceiling. Quantify all retained transcript biotypes together. Freeze the index recipe, sequence duplicate handling and checksums before full quantification. Check the inferred strand, compatible reads and mapping per library. Resolve conflicting strand calls before pooling results. [10]

> **A 50-base read is only part of a fragment**
>
> If library-specific insert measurements are unavailable, use an explicit mean of 150 bp and SD of 20 bp for every library. The kit guide reports a median near 150 bp and a typical span of 120-200 bp. Treat the median as an approximate center and a quarter of that span as a working SD. The SD is unmeasured. Section 6 varies the mean. [10, 11]

### Count input

Import Salmon estimates with tximport, using countsFromAbundance = "no" and DESeqDataSetFromTximport. Use the resulting estimated counts and effective-length offsets together. Reconcile all quantified transcript IDs to one gene each. Require exact agreement between count column order and metadata row IDs. TPM and FPKM are unsuitable as count inputs. [12]

## 5. Which findings qualify as evidence?

The primary family contains one two-sided interaction test per eligible protein-coding gene. The two time-specific tests answer different questions and form a separate, secondary family. [6, 7, 13]

### Define the genes and fit the model

Retain the complete gene summaries. For inference, subset to GTF gene_type = protein_coding with a positive count in at least one sample. This focuses testing on the coding response highlighted in the paper and reduces the number of hypotheses. It leaves noncoding signals outside the primary conclusions. Record each removal. Call the number remaining G.

Estimate median-of-ratios size factors with the tximport length adjustment, then fit gene-wise dispersions, their mean trend and moderated estimates in DESeq2. Use the parametric trend first and record any fallback to a local fit. Check size factors, abundance distributions, dispersion trends, convergence and MA plots. Broad asymmetric shifts can challenge the assumed reference scale. Without external calibration, absolute RNA per cell is unidentified. [6, 7, 14]

### Testing and multiplicity

Use two-sided Wald tests on unshrunken estimates for all three contrasts. Confirm resultsNames and the design columns before extraction. Apply DESeq2 independent filtering on mean normalized counts with alpha = 0.05. Use Benjamini-Hochberg (BH) adjustment across the retained valid primary tests. Report the threshold and tested denominator. A primary discovery requires adjusted p ≤ 0.05.

For both secondary contrasts, use the fitted covariance matrix, including the covariance in the 24-hour sum. Collect raw p-values with independent filtering off. Pool the valid tests across both times and apply BH once with n = 2G. Reserve unavailable tests in that denominator and display their results as missing. Use the same 5% target and label these findings secondary. [13]

### Influence, uncertainty and effect size

Keep Cook’s distance screening and disable automatic count replacement. Give a reason for each missing test, including failed fits or extreme influence. Flag all-zero groups. If both arms at a time are entirely zero for a gene, its ratio at that time is uninformative. Withhold biological interpretation of that ratio and the interaction. Independent filtering can leave a primary raw p-value with no adjusted value. Never recode missing tests as negative findings.

Report unshrunken log₂ effects, standard errors, pointwise 95% Wald intervals, raw p-values and adjusted values. Use apeglm on the interaction coefficient separately for ranking and display. Keep the original inference. Use no extra fold-change cutoff. The 5% FDR target concerns the expected false fraction of discoveries within a family under the procedure’s assumptions. [7, 16]

## 6. What would change the conclusion?

Only the treatment-by-time interaction addresses the primary question. Pathways and sensitivity checks help interpret that estimate. They cannot promote a gene that missed the primary threshold.

### One exploratory pathway analysis

Before gene testing, freeze a dated Reactome release and its human Ensembl-to-pathway mapping at all hierarchy levels. Focus interpretation on Transcriptional Regulation by TP53 (R-HSA-3700989) and G2/M Checkpoints (R-HSA-69481). Include all qualifying human pathways in the correction and report the two focal sets even if inconclusive or ineligible. [15]

Rank all genes with finite interaction Wald statistics, valid raw p-values and unambiguous human Ensembl gene IDs. Include low-mean genes with a valid test even if independent filtering removed their adjusted value. Use that full ranking as the universe, including nonmembers. Strip numeric version suffixes only after checking collisions. Log unmatched and ambiguous IDs and remove duplicate gene-pathway pairs.

Run fgseaMultilevel on the signed, unshrunken statistics in descending order. Use the standard signed score, weight 1, seed 104526, one worker and a stable Ensembl ID order for ties. Report the tie fraction. Keep sets with 15-500 ranked genes after intersection, following GSEA size guidance. Apply BH across eligible pathways at 5% exploratory FDR. Report normalized enrichment score, adjusted p-value and leading-edge genes. [17, 18]

A positive normalized score means enrichment toward more positive interactions. It cannot establish pathway activation. Group overlapping sets by hierarchy and shared leading edges after correction. Report the full table. Correlated genes can overstate evidence in a preranked test. [19]

### Two targeted sensitivity checks

| Risk | Analysis fixed before results |
|---|---|
| One influential library | Omit each library once and refit normalization, dispersions and coefficients on the original gene universe where estimable. Record unavailable fits. Inspect the range and sign of each estimate. Never drop a library because it increases significance. |
| Fragment length | If the fallback prior is used, repeat quantification with means of 140 and 190 bp at fixed SD 20. These bracket the standard center using alternative kit fragmentation conditions. Repeat the same model. Keep preprocessing, index and annotation fixed. [11] |

*Report sign changes, maximum absolute shifts, missing estimates and Spearman correlations of shared effects. Flag direction reversals. Keep the prespecified full-data result and explain fragility.*

## 7. How to read the result

Always report both time-specific effects alongside the interaction. The examples below use constructed log₂ effects from the design audit. They illustrate the sign convention and contain no observed gene expression.

| Illustration | 4 h | 24 h | Interaction | Meaning |
|---|---|---|---|---|
| Same effect despite drift | +1 | +1 | 0 | Unchanged ratio |
| Stronger induction | +1 | +2 | +1 | 2-fold to 4-fold |
| Weaker repression | −2 | −1 | +1 | ¼ to ½ of control |
| Reversal | +1 | −1 | −2 | 2-fold to ½ |

### Before testing any gene

Inspect variance-stabilized sample distances, correlations and PCA with group labels, sequencing depth, gene detection and known technical variables. Verify suspected swaps against the sample records. A PCA position alone cannot identify a mislabeled sample. Resolve QC decisions before inspecting differential statistics. Record any deviation, date, evidence and consequences.

### If there are few or no discoveries

Report the number of eligible genes, valid tests, filtered results and discoveries. Show the effect estimates and intervals. Zero discoveries means the data did not resolve time-dependent differences at the chosen FDR. Equivalence would require a justified margin and a different analysis. Preserve the thresholds even if a time-specific list is longer.

Two harvests cannot locate response onset or a peak. Bulk RNA reflects the sampled cells, including possible shifts in survival and cell-cycle composition. A pathway match with a different drug could support biological context. Independent replication would require separate HCI-2509 exposures with comparable controls and times.

### Evidence to retain

Keep the original sample map, QC decisions, gene and pathway universes, full result tables, contrast definitions, sensitivity summaries and a reproducible Quarto report. Pin containers, Nextflow, R and Bioconductor versions. Save reference and input checksums, parameters, logs, seeds, session details and the code revision. Keep large files outside Git.

> **What has been verified**
>
> Base R reproduced the design and contrast algebra, including four synthetic examples. Every single-sample omission preserved rank 4. Nine invalid cases failed as intended. No RNA-seq model was fitted. The next approval concerns the plan and the local environment.

## 8. Evidence and methods

### Study design and limits

[1. NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104526)  GSE104526. Human NGP series, sample labels and supplementary file listings.

[2. Gupta et al. (2018)](https://doi.org/10.18632/oncotarget.24035)  HCI-2509 in neuroblastoma. Figure 2 and sequencing methods. Oncotarget.

[3. Pishas et al. (2018)](https://doi.org/10.1158/1535-7163.MCT-18-0373)  SP-2509 and HCI-2509 nomenclature in Ewing sarcoma.

[4. Sherman et al. (2025)](https://doi.org/10.1021/acsptsci.5c00447)  Evidence for LSD1-independent effects in Ewing sarcoma.

[5. Lazic et al. (2018)](https://doi.org/10.1371/journal.pbio.2005282)  Experimental units and independent replication in cell culture.

### Expression model and measurement

[6. Love et al. (2014)](https://doi.org/10.1186/s13059-014-0550-8)  DESeq2. Dispersion estimation and differential expression.

[7. DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)  Interactions, independent filtering, Cook’s distance and shrinkage.

[8. Chhangawala et al. (2015)](https://doi.org/10.1186/s13059-015-0697-y)  Read length, gene expression and splice-junction detection.

[9. GENCODE human release 50](https://www.gencodegenes.org/human/release_50.html)  GRCh38.p14 region sets, transcript FASTA and GTF definitions.

[10. Salmon documentation](https://salmon.readthedocs.io/en/stable/salmon.html)  Single-end fragment length, library type and selective alignment.

[11. Illumina TruSeq RNA v2](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqrna/truseq-rna-sample-prep-v2-guide-15026495-f.pdf#page=124)  Guide 15026495 F. Fragmentation and insert size, PDF pp. 124-126.

[12. tximport vignette](https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html)  Gene-level estimates and length correction in DESeq2.

### Inference and pathways

[13. R statistics manual](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html)  Multiple testing with p.adjust, BH and the n argument.

[14. Evans et al. (2018)](https://doi.org/10.1093/bib/bbx008)  Assumptions behind between-sample RNA-seq normalization.

[15. Reactome](https://reactome.org/download-data)  Ensembl mappings for human pathway analysis.

[16. Zhu et al. (2019)](https://doi.org/10.1093/bioinformatics/bty895)  Heavy-tailed priors for effect-size shrinkage with apeglm.

[17. Bioconductor fgsea](https://bioconductor.org/packages/release/bioc/manuals/fgsea/man/fgsea.pdf)  Multilevel preranked gene-set enrichment and output fields.

[18. GSEA user guide](https://docs.gsea-msigdb.org/GSEA/GSEA_User_Guide/)  Gene-set size, filtering and interpretation of enrichment scores.

[19. Wu and Smyth (2012)](https://doi.org/10.1093/nar/gks461)  Gene correlation in competitive gene-set tests.

### Additional links

[Study runs](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA412925&result=read_run&fields=run_accession,experiment_accession,sample_alias,sample_accession,experiment_title,library_layout,read_count,base_count,fastq_bytes&format=json) · [NCBI SRP119279](https://www.ncbi.nlm.nih.gov/sra?term=SRP119279) · [TP53 regulation](https://reactome.org/content/detail/R-HSA-3700989) · [G2/M checkpoints](https://reactome.org/content/detail/R-HSA-69481)
