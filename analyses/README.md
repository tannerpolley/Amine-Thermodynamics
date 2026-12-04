# Analysis Workflows

Start with the [four-amine notebook](amines/notebook.qmd) for the reported
calibrations, stability evidence, and current commands. The `amines` workflow
owns generated displays and exact result records for MEA, DEA, MDEA, and AMP.
Its reported fit and phase records are under `amines/results/move/` in the
corresponding amine's `reported` directory.

From the repository root:

```bash
uv sync --locked --group dev
uv run --locked python -m analyses.amines.run --help
uv run --locked python -m analyses.amines.displays --check
```

With Poppler installed, use `displays --preview PDF` for scratch PNGs and
`displays --compare BEFORE.pdf AFTER.pdf` for per-page comparison.
`displays --compare COMMIT` checks generated displays against a Git revision.

- [Evidence map](evidence-map.qmd) links primary-source locators, reference
  rows, transformations, and retained results.
- [Parameter bundle](mea_parameter_bundle/notebook.qmd) retains the pre-rebuild
  MEA estimates, comparisons, and research history.
- [Reaction-reference control](amines/results/shared/historical-reference-control/)
  retains the comparison against the earlier system-pressure convention.
- [eNRTL evaluator comparison](mea_enrtl_evaluator/) records the corresponding
  legacy-model results.
- [Piperazine scoping](pz_scoping/) and the [follow-on route](part-ii-route.md)
  cover future amine and blend questions.

The [Quarto index](index.qmd) is the entry point to the analysis site. Install
Quarto and run `bash analyses/render.sh` from the repository root to build
its HTML from retained results. Keep disposable runs in ignored analysis
output directories.
