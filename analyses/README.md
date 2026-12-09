# Analysis Workflows

Start with the [four-amine notebook](amines/notebook.qmd) for the reported
calibrations, stability evidence, and current commands. The `amines` workflow
owns generated displays and exact result records for MEA, DEA, MDEA, and AMP.
The [checked analysis inventory](authority.json) records the canonical Wheel W
revision under `amines/results/move/`, including its fit, phase, ablation,
and salt-anchor records. The independently reviewed nine-arm #424 transfer
control is supporting evidence pending promotion. The sibling amine folders hold
earlier fits and pressure-basis replays plus supporting inputs that still feed
displays, replay, and manuscript checks. The inventory names those files and
their readers. It freezes legacy outputs, including the prototype folders.

From the repository root:

```bash
uv sync --locked --group dev
uv run --locked python -m analyses.amines.run --help
```

Run display parity against the
[Publications/papers/amine-thermodynamics](https://github.com/tannerpolley/Publications/tree/main/papers/amine-thermodynamics) manuscript checkout with
`displays --check --latex-root PATH`.

With Poppler installed, use `displays --preview PDF` for scratch PNGs and
`displays --compare BEFORE.pdf AFTER.pdf` for per-page comparison.
`displays --compare COMMIT` checks generated displays against a Publications Git revision.

- [Evidence map](evidence-map.qmd) links primary-source locators, reference
  rows, transformations, and retained results.
- [MEA parameter bundle archive](../docs/scientific/MEA_PARAMETER_BUNDLE_ARCHIVE.md)
  locates the pre-rebuild estimates, comparisons, and diagnostics on
  [the archive tag](https://github.com/tannerpolley/Amine-Thermodynamics/tree/archive/mea_parameter_bundle/pre-480-retirement/analyses/mea_parameter_bundle).
  The live bundle retains 79 files for runtime and evidence readers.
  [Archived historical overview](https://github.com/tannerpolley/Amine-Thermodynamics/blob/archive/mea_parameter_bundle/pre-480-retirement/analyses/mea_parameter_bundle/notebook.qmd).
- [Reaction-reference control](amines/results/shared/historical-reference-control/)
  retains the comparison against the earlier system-pressure convention.
- [eNRTL evaluator comparison](mea_enrtl_evaluator/) records the corresponding
  legacy-model results.
- [Piperazine scoping](pz_scoping/) and the [follow-on route](part-ii-route.md)
  cover future amine and blend questions.

The [Quarto index](index.qmd) is the entry point to the analysis site. Install
Quarto and run `bash analyses/render.sh` from the repository root to build
its HTML from retained results. Keep disposable runs in ignored analysis
scratch at .pse-runs/&lt;study&gt;/&lt;run&gt;/. Record each sweep in a compact case
table with outcomes, residuals, partial values, and refusal causes. Before
clearing scratch, preserve the compact case table and unique diagnostics
from never-integrated runs in approved storage outside the repository.
