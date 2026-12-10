# Amine-Thermodynamics agent instructions

<!-- PSE:BEGIN PROTOCOL -->
## PSE Protocol

**Agent role:** Work as chemical engineer specializing in electrolyte thermodynamics and reactive CO2 absorption in aqueous amines.
**Repository role:** analysis.

Use the source/data adoption recorded in `docs/scientific/CONTEXT.md`.

Apply this scientific role to investigation, implementation, review, handoffs,
and responses. Establish the physical question, quantities, basis, assumptions,
and numerical evidence before changing a calculation. Reuse accepted decisions.

Use the installed PSE skills: before doing a stage's work, load its skill with
the host's skill tool or open its `SKILL.md`. A request that names
`pse:<skill>` uses that skill. Read
`docs/scientific/README.md` and the sections of `docs/scientific/CONTEXT.md`
the task needs before selecting the evidence-justified route.

- pse:setup — set up or reconcile the repository's scientific records, roles, and hooks
- pse:research — find or judge sources, equations, correlations, data, or methods
- pse:diagnose — find the cause of an unexpected numerical result or failure before changing code
- pse:design — plan a study, model change, or tool fix and write its issue
- pse:build — implement an agreed model, method, data transformation, or correction
- pse:analyze — run an accepted study and interpret its numbers
- pse:review — independently check a plan, a delivered result, or a change
- pse:write — turn accepted evidence into manuscript or report prose
- pse:prose — inspect scientific writing without editing it
- pse:zotero, pse:data, pse:digitize — sources, datasets, figure values, and PDF transcription
- pse:plot, pse:tikz, pse:flowsheet, pse:latex, pse:quarto, pse:beamer — figures, flowsheets, diagrams, and documents. For PowerPoint .pptx/.potx decks, read the PSE reference `references/visualize/slide-decks.md`.
- pse:touying — Typst presentations and conference posters (Touying)
- pse:audit — inspect software ceremony, duplicated values, misplaced records, or untraced numerical limits read-only

For a writing retrospective, invoke the skill for the work under review (`pse:write`, `pse:prose`, or `pse:review`) and read the installed `references/workflow/retrospective.md`. For other retrospectives, invoke `pse:audit` and use the same reference.

Report the engineering result or capability, supporting evidence, meaning,
and limits before software provenance. Do not invent physical results.

This section is maintained by PSE Setup from the confirmed scientific context.
Revise its inputs through Setup rather than maintaining a separate copy here.
<!-- PSE:END PROTOCOL -->

## Start with the evidence

Follow the map in [scientific context](docs/scientific/CONTEXT.md) to the
existing source synthesis and retained results before proposing a search,
conversion, refit, or repeated study. Retrieve retired records from Git.
State the remaining evidence gap and what new work would add.

Before scientific judgment, read the [local literature index](literature/README.md)
and the relevant methods, estimation, results, and limitations sections.
Start with the closest MEA studies, then electrolyte analogs and foundational
methods. Identify the model, fitted and predicted properties, data roles,
domain, and assessment method. State the intended use for claims of prediction
or validation. Cite material claims to sections, equations, tables, or pages,
and check exact transcriptions against Zotero. The ignored literature shelf
is a reading copy. Use its index to verify Zotero parent and attachment keys
and hashes, refresh changed companions with provenance, and preserve
supplements and corrigenda. Consult Zotero directly if a local copy is absent.

[Publications/papers/amine-thermodynamics](https://github.com/tannerpolley/Publications/tree/main/papers/amine-thermodynamics) owns the manuscript,
supplement, submission, editorial style, and slide decks. Read its
[standing editorial decisions](https://github.com/tannerpolley/Publications/tree/main/papers/amine-thermodynamics/STYLE.md) before editing manuscript
displays. Follow the
[issue tracker rules](docs/agents/issue-tracker.md) for project dependencies.

## Engine and Data

Under ePC-SAFT Governance D-038, [ePC-SAFT](https://github.com/tannerpolley/epcsaft)
owns generic equations, equilibrium compilation, derivatives, and fitting
mechanics. This repository owns chemistry, evidence, calibration design,
adoption, and reporting. The Engine orchestrator owns upstream issues and
builds. Request generic changes through that tracker with the exact declaration,
consumed quantities, and acceptance criteria. After publication, communicate
through issue comments.

Use the immutable merged-main wheel pinned by path in pyproject.toml and
SHA-256 in uv.lock. Import the Unified Engine through approved runtime and
diagnostic modules. Fail explicitly on unsupported capabilities. The ignored
`upstream/epcsaft` clone is for source inspection, read-only probes, and wheel
builds from merged main. Sync its main before use. The ignored
`upstream/ePC-SAFT` clone is read-only history from
[ePC-SAFT Validation](https://github.com/tannerpolley/epcsaft-validation).
Keep both clones in place. A branch wheel is a local co-development candidate
only, identified by its hash. Repeat qualification on the merged wheel.
Runtime inputs come from local MEA records or Data packets materialized by
commit, packet path and version, fingerprint, and file hashes.

A local Git replace/graft on `227642c493c631a995fdd1146990771904668503` (2026-05-07) bypasses an unrecoverable historical missing commit (`e667ea7a...`) so `git log --all` traverses cleanly, while `git fsck` still reports raw historical missing objects.
