# Reproducing the NGP analysis

## Check the results from a clean checkout

Start with a full clone. Some checks use Git history to confirm that the Reactome mapping preceded gene testing. A source ZIP lacks this history. The following commands need only Git and Python 3.12 with the standard library. Run them in a terminal from the directory where you want the clone.

```bash
git clone https://github.com/farooq-abdelmalek/neuroblastoma-drug-response-rnaseq.git
cd neuroblastoma-drug-response-rnaseq
python3 scripts/study_report.py --check
```

This checks all 16 library totals, the interaction and time-specific results, the sensitivity summaries and the observed pathway scores against tracked evidence. It leaves the repository unchanged. No FASTQs or Docker images are needed. For the exact version of a release, check out its tag before running the checks.

| Goal | Command from the repository root | Additional requirements |
|---|---|---|
| Build the [searchable report](phase12-report.md) | `python3 scripts/study_report.py` | [Quarto CLI 1.10.18](https://quarto.org/docs/get-started/) |
| Export all primary gene results | `python3 scripts/review_de.py --export ../ngp-genes.tsv` | Use a fresh destination |
| Repeat the independent calculations | `Rscript --vanilla scripts/audit_study.R` | Base R 4.6.1 |
| Check design, controls and tests | [Audit instructions](phase13-audit.md#reproduce-the-checks) | Base R and Python. Install Pillow for figure checks |
| Regenerate a particular plot | [Figure guide](figures/README.md) | Pillow or base R and suitable fonts |

Open `reports/GSE104526-report.html` in a browser. Gene search works offline with JavaScript enabled. The report uses the original 150 bp model. Missing adjusted P values and comparisons with empty groups have distinct meanings, explained in the [gene lookup guide](phase12-report.md#reading-the-gene-lookup).

The [manual GitHub Actions workflow](../.github/workflows/evidence.yml) runs the Python checks without rendering HTML. It has read-only repository permissions. Base R and the original review archives provide additional local checks. The archived pathway analysis uses recorded fgsea simulation probabilities. The independent audit reconstructs the observed scores, leading edges and correction.

## What a full rerun requires

The original analysis ran in stages. The following records document how the data were produced. **A fresh clone can verify the results, but cannot replay every stage from reads without adapting the run-specific checks.** For example, [batch quantification](../scripts/quant_batch.py) requires a pilot receipt matching the original run. The receipt includes execution details that can differ on a new machine. Later stages also verify original files and hashes. The Git repository excludes fitted model objects and local run directories.

For a new experiment or a fresh run, keep a separate working directory and record new receipts. Retain the original evidence for comparison. Investigate discrepancies before accepting new hashes. Do not copy old receipts onto new results or disable the checks.

| Stage | Inputs and execution record |
|---|---|
| Environment | [Ubuntu under WSL2, Java 21 and Docker](environment.md), [Nextflow 26.04.9 smoke test](phase3-runtime.md). Keep data, references, work and results beside the checkout. The root `main.nf` runs the smoke test only. |
| Read acquisition | [Download and conversion](acquisition.md) and [acquisition audit](phase4-acquisition.md). The study used SRA-derived FASTQs. ENA compressed-file hashes apply only to the corresponding ENA files. |
| Library QC | [FastQC and MultiQC](phase5-qc.md) and [lane verification](phase5-review.md). All 16 single-end libraries were retained untrimmed. |
| Reference | [GENCODE v50](phase6-reference.md), [genome search](phase6-genome.md) and [Salmon index](phase6-index.md). Omit `--reuse-pilots` when the saved chromosome checkpoints are absent. This is a compact decoy reference. |
| Quantification | [Single-library pilot](phase7-pilot.md), [batch procedure](phase7-batch.md) and [read accounting](phase7-review.md). The primary fragment length assumption is 150 ± 20 bp (mean ± SD). |
| Gene analysis | [Import with tximport](phase8-gene-qc.md), [sample review](phase8-review.md), [DESeq2 model](phase9-differential.md) and [contrasts](phase9-review.md). The original sample-level objects are local. |
| Robustness | [Omissions and alternative fragment lengths](phase10-sensitivity.md). The 16 individual omission fits require the original review ZIP for full reconciliation. |
| Pathways | [Reactome release and transformations](../metadata/reactome/README.md) and [signed enrichment](phase11-pathways.md). A new simulation can vary near a threshold. |

The laptop used sequential quantification, generally four task CPUs and an 8 GiB container limit. Raw reads alone occupied 16.34 GiB. Keep a 30 GiB safety reserve on the physical host drive and follow each stage's storage checks. The available capacity inside WSL can exceed the remaining Windows disk space.

## Research record

The [statistical plan](statistical-analysis-plan.md) records the original hypotheses. The [lane adjustment](phase5-review.md#confirmed-sequencing-lanes-and-design-decision) applied the prespecified rule for a technical block. The [decision log](decisions.md) traces the analysis choices. The [independent computational audit](phase13-audit.md) records the checks on the Phase 12 snapshot. Earlier logs describe the project at the time of each step. The [changelog](../CHANGELOG.md) preserves the development history.

### Later verification on 30 December 2026

The Phase 13 audit recorded 261 local Python tests for the earlier snapshot. The [manual GitHub Actions run](https://github.com/farooq-abdelmalek/neuroblastoma-drug-response-rnaseq/actions/runs/52723192842) at [`0d0444d`](https://github.com/farooq-abdelmalek/neuroblastoma-drug-response-rnaseq/commit/0d0444d8f6117867d1dff44d0439ef0dac27fc6f) passed 265 Python tests and verified the report inputs and narrative counts. This later run covered the release materials. It did not rerun the original Phase 12 commit, refit models or process FASTQs.
