# Changelog

## Unreleased

- Add a graphical abstract, revise the report and distinguish archived verification from raw-read reanalysis. License the original code under MIT. The analysis plan and archived evidence are unchanged.

- Check the archived gene, sensitivity and pathway results in base R. Clarify the limits of the MYCN finding across assays.

- Add a standalone Quarto report, searchable gene estimates, clean-checkout instructions and a manual evidence audit.

- Reconcile all 1,403 Reactome results, archive both focal leading edges and add Figures 20–22. Update the workflow diagram.

- Audit Phase 11 eligibility and add a single signed Reactome enrichment analysis with independent score, leading-edge and multiple-testing checks.

- Reconcile fragment-length sensitivity for 17,845 genes across three contrasts. Archive the two refits and add Figure 19 with joint retention and TP53 uncertainty.

- Verify both alternate Salmon cohorts. Add gene-level refits on the original gene set, with checks of effect direction, rank, missing estimates and adjusted decisions.

- Record four Salmon timing trials and add resumable, serial quantification for both alternative fragment lengths. The primary 150 bp results remain unchanged.

- Archive the 16 omission checks and illustrate KLF5 sensitivity in Figure 18. Add an isolated Salmon timing comparison at four and eight threads.

- Add a Phase 10 full-model reproduction check, 16 sequential library omissions and an audit of sign changes, shifts, rank correlations and unavailable estimates.

- Refine ten QC and expression figures, document the analytical palette and label reproducibly selected genes on the volcano plots. The underlying estimates and tests are unchanged.

- Archive and verify 17,845 gene results, report 6,294 interactions, flag KLF5 for sensitivity checks and add Figures 13-17.

- Freeze Reactome 98 and add the lane-adjusted DESeq2 interaction workflow, pooled secondary tests and separate apeglm display estimates.

- Audit gene-level sample profiles and retain all 16 libraries. Add Figures 10–12 and update the workflow.

- Add a two-step Nextflow workflow for gene-level import and blind sample QC. Verify all 16 Salmon estimates and preserve the complete gene summaries.

- Reconcile all 16 primary quantifications, add Figure 09 and update the workflow. Preserve the full cohort for gene-level QC.

- Archive the first study quantification and add serial Nextflow tasks with independently verified checkpoints for the remaining libraries.

- Start Phase 7 with a single-library Salmon workflow, read-only inputs, automatic library type inference and offline checks on the pilot outputs.

- Reconcile the final reference audit against all 9,084 genomic probe outcomes and document sequence ambiguity in Figure 08.

- Archive the verified Salmon index report, update Figure 01 and add offline and local checks for index integrity and probe ambiguity.

- Record the 194-contig candidate assembly and Figure 07. Add a bounded Salmon index build with duplicate reconciliation, synthetic probes and artifact hashes.

- Record chromosome 1 results and add resumable extended candidate assembly across 194 primary contigs, reusing verified chromosome 1 and 22 searches.

- Audit the completed chromosome 22 comparison, plot Figure 06 and prepare reusable chromosome 1 candidates under a 6 GiB container limit.

- Reconcile duplicate decoys against exact sequences, Salmon cluster IDs and the index log. Support a retry using only the ten saved discovery batches.

- Record all-target capacity results and add a checkpointed chr22 screen that reuses the known-origin test panel.

- Archive the paired pilot, reconcile the four arms and add Figure 05. Add a temporary full-target capacity check with the existing chr22 pilot decoys.

- Add a paired simulation comparing transcript-only, MashMap, minimap2 and combined reference indexes on the first chromosome 22 batch.

- Archive the paired chromosome 22 pilot and plot mapper runtime, peak memory and directional region overlap in Figure 04.

- Record exact sequence sharing within the first batch and add a reference-only minimap2 comparison with alignment validation.

- Add a study workflow diagram and a common visual style for the lane QC and simulated decoy figures.
- Archive the first chromosome 22 batch measurements and pause scaling for runtime and specificity review.

- Add a sequence diagram and measured read totals from the Phase 6B synthetic pilot.
- Checkpoint whole-transcript searches on chromosome 22 within a 20-minute search budget per launch. Document the control result, timeout and restart procedure.

- Diagnose the empty MashMap 2 control at 13dc7bf. Record the observed window sizes, add independent synthetic background and verify the identity of each positive match before indexing.

- Record the verified synthetic assignments and chromosome 22 resource measurements. Add the first candidate compact-decoy shard using MashMap 2 and whole-transcriptome queries.

- Handle Salmon 1.12.0's numeric logging locale inside the isolated pilot container. Check the locale before indexing and record the runtime script hash.

- Record agreement on all three GENCODE reference products. Add a synthetic Salmon test and chromosome 22 MashMap resource pilot pending WSL execution.

- Pin the compressed GENCODE v50 inputs. Support offline import when WSL cannot reach EBI and report transcript sequences shared across gene IDs.

- Add a reproducible R figure for lane and duplication QC. Start Phase 6 with GENCODE release 50 source verification and transcript-to-gene preparation.

- Verify full FASTQ lane counts and the corrected synthetic fixture. Apply the prespecified technical block rule before expression analysis. Retain all 16 libraries untrimmed.

- Reconcile raw FastQC and MultiQC metrics across 16 libraries. Record the untrimmed retention decision, validate candidate lane contrasts, and provide full-header lane verification.

- Close Phase 4 after the Ubuntu rehash and GitHub synchronization at c1bf573. Add Phase 5 raw QC workflow and offline report checks pending live pilot.

- Establish the repository, register the approved scientific design, and add design regression tests.
- Prepare and verify a containerized infrastructure smoke workflow and cached rerun in Ubuntu WSL2. Pin the retrieved image digest for reproducibility.

- Add frozen ENA file manifest, exact live-metadata reconciliation, resumable transfer and integrity verification with offline regression tests.
- Add isolated single-run SRA fallback pilot and synthetic tests; pin the user-verified NCBI SRA Toolkit 3.4.1 image. Full acquisition remains pending pilot results.
- Record successful real pilot and prepare sequential SRA batch workflow with source identity freezing, pilot reuse, explicit verified-archive cleanup and storage cap.
- Record and audit the completed 16-run acquisition, including exact public metadata, SRA source identities, and regenerated FASTQ integrity evidence.
