# Scientific and engineering decisions

## Phase 0 — approved

Local execution is preferred. Budget 4 task CPUs and 8–10 GiB aggregate memory, preserve at least 30 GiB free disk space. The permanent execution location is planned on an Ubuntu WSL2 Linux filesystem under ~/projects/bulk-rnaseq/, subject to verification of backing drive and permissions. Do not use academic HPC without authorization.

## Phase 1 — approved

GSE104526 was selected after comparison of 13 studies (12 oncology studies and a technical fallback). The three highest-ranked studies were GSE104526 (88/100), GSE145482 (86/100), GSE145171 (78/100). No published hit counts or significance drove selection. GSE104526 consists of 16 single-end libraries, 340,194,313 archived spots and 15,999,909,777 compressed bytes (~14.90 GiB). The provisional peak disk estimate is ~49.90 GiB. See [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104526) and [ENA](https://www.ebi.ac.uk/ena/browser/view/PRJNA412925).

## Phase 2 — approved

The approved plan is preserved verbatim as a historical prespecification in statistical-analysis-plan.md. Its original proposed-status wording reflects its creation date; approval was subsequently granted by the project owner. The treatment-by-time interaction is the primary endpoint, with separate time-specific comparisons secondary. The independence of reported biological replicates and unknown batch structure remain limitations. Use Salmon, tximport, DESeq2 and Reactome/fgsea in later phases; exact tool images and reference checksums will be resolved before use. No expression data have been inspected.

## Phase 3 - runtime verified; final synchronization pending

Keep the first commits in a local staging repository because WSL access and Docker daemon access failed in the restricted Windows session. Git Bash also failed to create an MSYS runtime object. This is not proof that the user's interactive Ubuntu session is broken. Preserve history through a Git bundle and migrate into Linux after the runtime is checked. Configured Git identity is repository-local, using the account-derived GitHub noreply address; confirm attribution on GitHub before pushing. No external repository has been created and no push authorized.

Use Nextflow DSL2 and Docker. Target Nextflow 26.04.9 and Java 21 LTS. The owner retrieved the dated Ubuntu image, verified its digest, and passed the initial workflow and cached rerun. The configuration now pins that digest; the revised harness requires a final Ubuntu rerun. See phase3-runtime.md. Base R 4.6.1 supports the existing design checks; the biology toolchain remains deliberately uninstalled until its corresponding phases. The code license awaits an owner decision.
