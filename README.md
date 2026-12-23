# Time-dependent transcriptional response to HCI-2509 in NGP neuroblastoma

An incremental, reproducible bulk RNA-seq project using public data from [GSE104526](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104526).

## Research question

Which protein-coding genes exhibit different drug-versus-vehicle expression ratios after 4 and 24 hours of exposure to HCI-2509 in MYCN-amplified NGP neuroblastoma cells?

The design includes 16 reported biological samples, four in each time-by-treatment group. The primary estimand is the log2 drug-by-time interaction. The approved [statistical analysis plan](docs/statistical-analysis-plan.md) defines the tests, sensitivity analyses and interpretation limits.

## Development status

Phase 3: repository initialized, restored into Ubuntu, and initial Linux/Docker smoke and cached rerun verified. See [runtime verification](docs/phase3-runtime.md). No FASTQ, reference sequences, counts or differential expression results have been acquired or analyzed. No biological results are claimed.

## Verify the design

From the repository root, using R 4.6.1 (base R only):

```bash
Rscript --vanilla tests/check_design.R metadata/GSE104526_design.tsv
```

This checks accession identity, design rank, contrast directions, and rejection of invalid metadata. The synthetic examples are not expression measurements.

## Run the infrastructure smoke test

Follow [environment and migration instructions](docs/environment.md). The smoke workflow only copies a synthetic text fixture using a container; it tests file staging and execution, not RNA-seq. Do not start data acquisition until Phase 4 is authorized.

## Files

- `metadata/` — published sample and run identities, not a download manifest.
- `docs/` — scientific decisions and installation instructions.
- `tests/` — design regression checks and synthetic smoke fixture.
- `main.nf`, `nextflow.config`, `modules/` — incremental DSL2 workflow.
- `scripts/` — runtime verification commands.

Sequencing inputs, references, work caches and generated outputs live outside the tracked repository. Code licensing will be selected before public release.

## Sources

- [GEO GSE104526](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104526)
- [Gupta et al., Oncotarget (2018)](https://doi.org/10.18632/oncotarget.24035)
- [ENA PRJNA412925](https://www.ebi.ac.uk/ena/browser/view/PRJNA412925)
