# Human Reactome pathway membership, release 98

Frozen on 28 December 2026 before fitting gene-level models, as specified in [section 6](../../docs/statistical-analysis-plan.md). Source credit goes to [Reactome](https://reactome.org/download-data), [October 2026 release](https://doi.org/10.5281/zenodo.24067822), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The [official all-level file](https://download.reactome.org/98/Ensembl2Reactome_All_Levels.txt) contains multiple species and identifier types. The [extraction script](../../scripts/freeze_reactome.py) retained human ENSG to R-HSA links across all hierarchy levels, removed repeated pairs, kept pathway names and sorted by pathway then gene. The result has 160,436 unique pairs, 13,193 genes and 2,843 pathways. The two focal sets have 424 and 171 genes before intersection with the eventual ranking. No study data informed the selection.

Run `python3 scripts/freeze_reactome.py` to audit the compressed TSV. To reproduce it, pass `--source /path/to/Ensembl2Reactome_All_Levels.txt`. The [manifest](v98.json) records SHA-256 values of the full download and the uncompressed derivative. Pathway testing remains a separate step.
