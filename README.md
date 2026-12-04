# Amine Thermodynamics

This repository contains the source data, calculations, and manuscript for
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
uv run --locked python -m analyses.amines.displays --check
```

Quick validation checks changed-file size and path portability, entry-point
documentation links, the MEA data inventory, Ruff, and the root tests.
`confidence` also checks the manuscript displays. Scientific arrays and long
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

The manuscript, *Modeling CO₂ solubility in aqueous alkanolamine solutions with
ePC-SAFT*, was submitted to *Fluid Phase Equilibria* on 2026-11-30. The
[submission record](docs/scientific/latex/submission_metadata.yml) identifies
the submitted sources and exact data and parameter records. Cite the
[Zenodo reproducibility archive](https://doi.org/10.5281/zenodo.24802371) using
[CITATION.cff](CITATION.cff).

```bash
bash scripts/build_manuscript.sh
uv run --locked python scripts/check_manuscript_freshness.py
uv run --locked python scripts/check_manuscript_freshness.py --document supplement
uv run --locked python scripts/check_latex_hygiene.py
```

The build writes PDFs and verification receipts under the ignored
`docs/scientific/latex/builds/` directory. The [editorial decisions](docs/scientific/writing/STYLE.md)
govern manuscript and figure changes. Use Poppler for scratch PNG previews.

```bash
uv run --locked python -m analyses.amines.displays --preview docs/scientific/latex/builds/main.pdf
uv run --locked python -m analyses.amines.displays --compare before.pdf after.pdf
```

Repository software and original documentation use the [MIT License](LICENSE).
Third-party experimental data and sources retain their terms and provenance.
