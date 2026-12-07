# Amine Thermodynamics

This repository contains the source data and calculations for
four aqueous alkanolamine calibrations for CO₂ absorption (MEA, DEA, MDEA, and
AMP). The current models, stability searches, and display inputs are indexed
in the [amines notebook](analyses/amines/notebook.qmd). The
[scientific context](docs/scientific/CONTEXT.md) records their intended use,
conditions, and source lineage.

## Setup and checks

Use Python 3.13 via uv on x86-64 Linux with glibc 2.39 or newer. A C compiler
and the locked Cython and NumPy build dependencies support the legacy
PC-SAFT baseline from Git. The current ePC-SAFT wheel is tracked in
`build/engine-wheels/`. Its path in `pyproject.toml` and SHA-256 in `uv.lock`
define the runtime pin. The [wheel qualification](analyses/amines/results/shared/wheel-qualification-38fba6d4/README.md)
records how the current evaluator reproduces results fitted with the earlier wheel.

```bash
uv sync --locked --group dev
uv run --locked python scripts/validate_project.py quick
uv run --locked pytest -q mea_enrtl/tests
```

Quick validation checks changed-file size and path portability, entry-point
documentation links, the MEA data inventory, Ruff, and the root tests.
Scientific arrays and long
run logs belong in their owning analysis. Keep disposable output in ignored
run directories. New and modified JSON files have a 100 KiB and 3,000-line
limit. The tracked Engine wheel archives are exempt from the file-size limit.

## Repository map

- [Amine analyses](analyses/README.md) describe active commands and retained studies.
- [MEA package](src/MEA/) loads solvent specifications and reference observations.
- [Reference data](data/reference/MEA/) contains reusable observations and provenance.
- [MEA eNRTL evaluator](mea_enrtl/README.md) owns a separate legacy-model comparison package.
- [Scientific records](docs/scientific/README.md) route research and evidence review.

## Manuscript and citation

[Publications/papers/amine-thermodynamics](https://github.com/tannerpolley/Publications/tree/main/papers/amine-thermodynamics) owns the manuscript,
supplement, submission record, editorial style, and slide decks. The
manuscript, *Modeling CO₂ solubility in aqueous alkanolamine solutions with
ePC-SAFT*, was submitted to *Fluid Phase Equilibria* on 2026-11-30. Cite the
[Zenodo reproducibility archive](https://doi.org/10.5281/zenodo.24802371) using
[CITATION.cff](CITATION.cff).

This repository renders displays from its retained results into the external
manuscript checkout. Run parity separately from standalone analysis validation.

```bash
uv run --locked python -m analyses.amines.displays --check --latex-root ../Publications/papers/amine-thermodynamics
```

Omit `--check` to regenerate displays. The renderer accepts
`AMINE_PUBLICATIONS_ROOT` or defaults to the sibling path above. Pass an explicit
path when working from a linked Git worktree. For a new reproducibility deposit,
stage from the selected science commit and pass the matching Publications checkout
to `stage_manuscript_deposit.py` and `upload_manuscript_deposit.py draft` with
`--manuscript-root`. Materialize any additional Engine wheels declared in
the submission metadata under `build/engine-wheels/`. To reproduce the
submission, use the original tools
and layouts in the science checkout at `fpe-submitted-2026-11-30`. Its
submission metadata records the exact deposit source commit.

Repository software and original documentation use the [MIT License](LICENSE).
Third-party experimental data and sources retain their terms and provenance.
