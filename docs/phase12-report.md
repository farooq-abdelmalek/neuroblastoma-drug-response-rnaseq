# Phase 12 · Rebuilding the scientific report

The [Quarto source](../report/study.qmd) summarizes the evidence archived at [511901a](https://github.com/farooq-abdelmalek/neuroblastoma-drug-response-rnaseq/tree/511901a). Later edits clarified the [cross-assay interpretation of MYCN](phase13-audit.md) and the treatment-by-time comparison without changing that evidence. The report includes five figures and a local search of 17,845 gene records. Search by exact symbol or by Ensembl gene ID with or without a version suffix. For ambiguous symbols such as CD99, review all returned IDs.

## Reproduce from a fresh checkout

Use a full Git checkout with Python 3.12 and [Quarto CLI 1.10.18](https://quarto.org/docs/get-started/). The report builder uses the Python standard library. Run from the repository root.

```bash
python3 scripts/study_report.py
```

Open `reports/GSE104526-report.html` in a browser. The file embeds all figure and lookup data. Enable JavaScript for gene search. The external source links need internet access. Generated HTML stays outside version control. The template has fields supplied by the [builder](../scripts/study_report.py), so rendering the template directly skips the required data checks.

- Pass `--quarto /path/to/quarto` for installations outside PATH and `--out /path/to/folder` for another destination.
- Use `python3 scripts/study_report.py --check` for an offline evidence check without Quarto. The [manual GitHub Actions workflow](../.github/workflows/evidence.yml) runs this command and the Python suite with read-only repository access. It does not publish artifacts. The visual regression tests skip when Pillow is unavailable.
- Check the design with `Rscript --vanilla tests/check_design.R metadata/GSE104526_design.tsv` and `Rscript --vanilla tests/check_lane_design.R`. The latter tests the actual lane-adjusted model.

## What the checks cover

The builder reconstructs the [primary gene evidence](phase9-review.md), checks the 16 library totals and recomputes discovery counts from gene-level decisions. It checks hashes for the omission summary and retention histogram, verifies the original discovery IDs, and recounts stable directions from the archived omission table. It audits both [fragment-length refits](phase10-sensitivity.md), then recalculates observed [pathway scores, leading edges and BH adjustment](phase11-pathways.md) using the recorded fgsea probabilities.

The build verifies that the rendered file has one title, contains every lookup record and all five original PNGs, and requires no separate script or image files. The [figure guide](figures/README.md) provides separate commands for regenerating figures.

This verifies the report against archived evidence. A raw-read reproduction would additionally require downloading the FASTQs and reference, rebuilding the index, redoing quantification and fitting the models. The report leaves the primary decisions unchanged. It provides no independent biological replication.

## Reading the gene lookup

- **MYCN** illustrates a stronger relative decrease at 24 h. **CDK2** illustrates an early decrease that attenuates.
- **KLF5** shows an influence warning. The effect size changed markedly when one library was omitted.
- **FGR** has a filtered adjusted interaction P value. Its estimated effect remains visible.
- **CFTR** illustrates a harvest with zero counts in both arms. The corresponding effect and interaction are withheld in this display.
- All intervals are pointwise. The two time-specific tests share one correction family, separate from the primary interaction. Gene lookup is exploratory and does not introduce new tests.
