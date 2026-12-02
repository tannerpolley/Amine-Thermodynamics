# Amine-Thermodynamics agent instructions

<!-- PSE:BEGIN PROTOCOL -->
## PSE Protocol

**Agent role:** Work as chemical engineer specializing in electrolyte thermodynamics and reactive CO2 absorption in aqueous amines.
**Repository role:** analysis.

Use the source/data adoption recorded in `docs/scientific/CONTEXT.md`.

Apply this scientific role to investigation, implementation, review, handoffs,
and responses. Establish the physical question, quantities, basis, assumptions,
and numerical evidence before changing a calculation. Reuse accepted decisions.

Use the installed PSE skills: before doing a stage's work, invoke its skill
(Claude Code: the Skill tool; Codex: open its SKILL.md). A delegated task routes
by its role, and a request that names `pse:<skill>` uses that skill. Read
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
- pse:plot, pse:tikz, pse:flowsheet, pse:latex, pse:quarto, pse:beamer — figures, flowsheets, diagrams, and documents. For PowerPoint .pptx/.potx decks, read the PSE reference `references/visualize/slide-decks.md` first, then use pptx.
- pse:audit — inspect software ceremony, duplicated values, misplaced records, or untraced numerical limits read-only
- delegated roles — review: pse:review; implementation: pse:build; design: pse:design; research: pse:research; diagnosis: pse:diagnose; test: pse:analyze; analysis: pse:analyze; writing: pse:write

For a writing retrospective, invoke the skill for the work under review (`pse:write`, `pse:prose`, or `pse:review`) and read the installed `references/workflow/retrospective.md`. For other retrospectives, invoke `pse:audit` and use the same reference.

Report the engineering result or capability, supporting evidence, meaning,
and limits before software provenance. Do not invent physical results.

This section is maintained by PSE Setup from the confirmed scientific context.
Revise its inputs through Setup rather than maintaining a separate copy here.
<!-- PSE:END PROTOCOL -->

PSE execution mode: direct.

## Startup Reads

- The map in `docs/scientific/CONTEXT.md` identifies established estimation research, completed studies and unresolved questions. Before proposing a search, conversion, fit or repeated study, follow the relevant map entry to its existing source synthesis and retained results. Use Git history for retired records; distinguish an unreadable reference from absent research. Report the precise remaining gap and what new evidence the proposed work would add.

- Read `docs/.codex-journal/user_preferences.md` when it exists.
- Read `docs/.codex-journal/project_memory.md` when it exists.

## Literature before scientific judgment

- Before making scientific claims, judging a parameter bundle, or proposing modeling, fitting, validation, uncertainty, or absorber-use strategy, read `literature/README.md` and the relevant paper Markdown files it indexes. Read the actual methods, parameter-estimation, results and limitations sections; titles, abstracts, repository summaries and previous agent answers are not substitutes.
- Establish normal practice from the closest MEA studies first, then relevant MDEA/electrolyte analogs and foundational methods. Identify each paper's model, fitted versus predicted properties, data use, domain and assessment method before recommending a different standard. Distinguish published convention, repository policy and your engineering recommendation; terms such as “predictive,” “validated” and “defensible” require an explicit intended use.
- Support material literature claims with the paper and a section, equation, table or page locator. State which sources you actually read and what remains inference or unknown. Check equation/table transcriptions against the Zotero PDF when their exact form matters.
- `literature/` is an ignored local reading copy, not a new source authority. Use `literature/index.csv` for Zotero parent/attachment keys and source hashes; verify relevant companions against current Zotero files before relying on them, and refresh changed copies with provenance. Preserve supplements, corrigenda and distinct versions.
- If the folder or a required paper/companion is missing, report that gap and inspect the existing Zotero source through the approved source workflow before asserting a literature-backed conclusion. Copying a paper does not mean it has been read. Do not infer missing evidence or impose acceptance thresholds as established practice without sources.

## Memory Policy

- Keep user preferences and durable project facts concise, date-stamped, and deduplicated.
- Do not update memory for routine Q&A or small one-off work.
- Do not store secrets, add placeholder entries, or create new agent memory, including `.codex`, `$HOME/.codex/projects`, or Claude auto memory.

## ePC-SAFT Cross-Repo Integration

- This is an official downstream application under ePC-SAFT Governance D-038.
- The Engine repository is the public `tannerpolley/epcsaft`, checked out at `/home/tnnrpolley21/Workspaces/Engineering/epcsaft`. It owns current Engine source, issues and new requests.
- Historical Engine commits, including `391dfe5d` behind the retained Part I results, live in `tannerpolley/epcsaft-validation` (formerly the private `tannerpolley/ePC-SAFT`). Its issues are read-only history.
- Engine owner paths are relative to that repository:
  - Owner map: `docs/scientific/README.md` and `docs/scientific/CONTEXT.md`; accepted decisions: `docs/scientific/decisions/`.
  - Budgets: `ARCHITECTURE.yaml`, explained in `docs/scientific/code-budgets.md`; equations: `engine/docs/equations.md`; algorithms: `engine/docs/science/algorithms.md`.
  - Plans: issues in `tannerpolley/epcsaft`.
  - Code: `engine/native/<layer>/` and `engine/src/epcsaft/`; tests: `engine/tests/`; evidence: `tannerpolley/epcsaft-validation`.
- The Unified Engine is one `epcsaft` wheel with `epcsaft`, `epcsaft.equilibrium`, and `epcsaft.regression`. Do not install split packages or use compatibility imports.
- Prefer uv-managed workflows. Use `.venv/bin/python` only for interpreter-specific debugging or repo-local troubleshooting.
- Normal and final work uses one immutable Engine wheel built from a merged Engine `main` commit and pinned by SHA-256. Never import an Engine source checkout.
- Keep Engine equations, generic equilibrium compilation, exact derivatives, and generic parameter fitting mechanics in the Engine repository.
  - The Engine orchestrator owns Engine issues, their bodies and their builds. When MEA needs a generic change, open or comment on an Engine issue stating the MEA use case: the exact declaration, the quantities consumed and their acceptance criteria. After publication, communicate only through comments.
  - The ignored clone `upstream/epcsaft` of `https://github.com/tannerpolley/epcsaft.git` is for reading current Engine source, read-only probes, and building wheels from merged `main`. Sync its `main` to `origin/main` before each use. Do not edit Engine source there unless the owner hands that Engine issue to this repository.
  - The ignored clone `upstream/ePC-SAFT`, with remote `https://github.com/tannerpolley/epcsaft-validation.git`, is read-only: use it only to read Engine source at historical commits such as `391dfe5d`. Do not delete, re-clone or move it.
  - A wheel built from an unmerged branch is a candidate for local co-development only, recorded by SHA-256. Repeat any qualification on the merged-commit wheel before final use.
- MEA may run direct Engine calculations against MEA-owned inputs; that does not move generic method ownership.
- Keep MEA chemistry hypotheses, source data, model selection, parameter fitting, validation, parameter adoption, figures, and the thermodynamics manuscript in this repository.
- `upstream/epcsaft` and `upstream/ePC-SAFT` are the only nested repositories. No submodules, other nested repositories, or sibling-source runtime imports.
- Reusable scientific packets are materialized from Data by exact commit, packet path/version, fingerprint, and file hashes. Do not discover sibling repositories at runtime.
- Keep Engine interactions behind the approved runtime and diagnostic modules. Unsupported scientific capabilities must fail explicitly; do not restore old APIs or local equation copies.

## Engineering Methods And Issue Tracking

- Read `docs/agents/methods.md` before using Matt engineering methods or Project Truss.
- Issues on the `origin` host are the authoritative tracker; follow `docs/agents/issue-tracker.md`.
