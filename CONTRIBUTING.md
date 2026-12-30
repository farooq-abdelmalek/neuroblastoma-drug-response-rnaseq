# Contributing

## Report a problem

[Open an issue](https://github.com/farooq-abdelmalek/neuroblastoma-drug-response-rnaseq/issues) with the commit or release, the command you ran, your software versions and the difference between the expected and observed results. For a question about a finding, identify the figure, gene or pathway and the comparison you are reading.

A short log excerpt or a small synthetic example is usually enough to reproduce a software problem. Remove credentials and personal information. Keep raw reads, reference files and caches out of Git and issue attachments.

## Propose a change

Open a pull request for one change at a time. Explain what changed, why it matters and how you checked it. For a correction to a result, link the original evidence and identify the affected tables or figures.

For a new analysis, document the hypothesis, method and decision criteria before looking at the results. Describe any departures from the [statistical analysis plan](docs/statistical-analysis-plan.md) in the [decision log](docs/decisions.md). Synthetic and downsampled test inputs can demonstrate software behavior. Biological conclusions require the study data.

## Check your work

From the repository root, run the design checks and relevant regression tests before staging changes. The example below runs the full Python suite. The [audit guide](docs/phase13-audit.md#reproduce-the-checks) lists dependencies and additional checks.

```bash
Rscript --vanilla tests/check_design.R metadata/GSE104526_design.tsv
Rscript --vanilla tests/check_lane_design.R
python3 -m unittest discover -s tests -p 'test_*.py'
```

Review `git status` and `git diff` before staging. Check `git diff --cached` and run `python3 tests/check_git_hygiene.py` before committing. Use a short commit subject such as `docs: clarify the interaction contrast`. Include the checks you ran and any limitations in your pull request.
