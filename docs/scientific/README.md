# Start scientific work here

Read the [scientific context](CONTEXT.md) for the physical question, intended
use, Engine boundary, and existing evidence. The [document authority index](DOCUMENT_AUTHORITY_INDEX.md)
locates the owning records. The [scientific plan](PREDICTIVE_MEA_PROGRAM.md)
defines the assessment sequence and GitHub owns task state.

- [Four-amine notebook](../../analyses/amines/notebook.qmd) records the
  reported models and current analyses.
- [Evidence map](../../analyses/evidence-map.qmd) connects source locators to
  data and calculations.
- [Publications/papers/amine-thermodynamics](https://github.com/tannerpolley/Publications/tree/main/papers/amine-thermodynamics) owns the manuscript,
  supplement, submission and archive metadata, editorial style, and slide decks.
  Read the [standing editorial decisions](https://github.com/tannerpolley/Publications/tree/main/papers/amine-thermodynamics/STYLE.md) before editing
  manuscript displays.
- [Pre-rebuild bundle archive](MEA_PARAMETER_BUNDLE_ARCHIVE.md)
  ([archived notebook](https://github.com/tannerpolley/Amine-Thermodynamics/blob/archive/mea_parameter_bundle/pre-480-retirement/analyses/mea_parameter_bundle/notebook.qmd))
  and [September audit](REPOSITORY_AUDIT_2026-09-08.md) document earlier work.

Use the installed PSE skill for the work stage. For literature, start with
the registered Zotero Companion project `mea-thermodynamics`.

```bash
pse-zotero wiki-context mea-thermodynamics --query "<terms>" --json
pse-zotero wiki-evidence <ZOTERO_KEY> --query "<terms>" --json
```

Use `wiki-context --global --query "<terms>" --json` if the project view has no
match. The Zotero source and its verified locator support scientific claims.
The ignored [literature shelf](../../literature/README.md) is a local reading
copy of the source files.
