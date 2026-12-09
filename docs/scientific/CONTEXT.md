# Scientific context

repository role: analysis

## Agent role

agent role: chemical engineer specializing in electrolyte thermodynamics and reactive CO2 absorption in aqueous amines

## Question and intended use

- Status: authoritative repository definition under ePC-SAFT Governance D-038 (reconciled 2026-12-02)
- Scope: reactive $\text{CO}_2$ absorption thermodynamics in four aqueous alkanolamines — MEA (primary), DEA (secondary), MDEA (tertiary), and AMP (sterically hindered primary) — on one fixed, salt-anchored explicit-ion ePC-SAFT base, plus downstream process/column interfaces and follow-on amine/blend scoping (`PZ`, binary blends).
- Current publication & parameter status (2026-12-03):
  - **Submitted manuscript:** *Modeling $\text{CO}_2$ solubility in aqueous alkanolamine solutions with ePC-SAFT*, submitted to *Fluid Phase Equilibria* (tag `fpe-submitted-2026-11-30`, [Zenodo deposit](https://doi.org/10.5281/zenodo.24802371); current manuscript and submission records in [Publications/papers/amine-thermodynamics](https://github.com/tannerpolley/Publications/tree/main/papers/amine-thermodynamics)).
  - **Active workflow & reported models:** `analyses/amines/` (`run.py`, `fit.py`, `phase.py`, `properties.py`, `displays.py`, `notebook.qmd`) owns the current four-amine calibrations and phase-stability searches under the `reported` directories under `analyses/amines/results/move/`, fitted on Engine wheel W (`epcsaft` commit `c8867574`, SHA-256 `48309bb7…`). `pyproject.toml` and `uv.lock` pin Engine `38fba6d4` (SHA-256 `9a87674e…`), which replays the fits without material change (`analyses/amines/results/shared/wheel-qualification-38fba6d4/README.md`). Verify manuscript displays with `displays --check --latex-root PATH` against the selected Publications checkout.
  - **Active post-submission tracks:**
    - `#451`: [Tangent-plane stability schematic](https://github.com/tannerpolley/Publications/tree/main/papers/amine-thermodynamics/figures/tangent-plane-stability.tex) for the FPE revision.
    - `#450`: MEA rich-loading/stripper prototypes under `analyses/amines/results/prototype/` and `docs/scientific/research/mea-vle-reconciliation.md`. Independent review approved the `PAS′` prototype at `7ea696bfa`. The [Paper 2 curation ledger](research/paper2-curation.md) records the handoff to `MEA-Absorption-Column` #120 and its standalone MEA scope.
    - `#424`: supporting transfer-claim control refits (`analyses/amines/results/move/shared/transfer-control/`). The three searches left open on `c8867574` closed on `38fba6d4`. Transfer holds for DEA, fails for MDEA, and the AMP release is inadmissible. Independent review approved the completed study. Promotion to current authority is pending. [Issue #424 closeout](https://github.com/tannerpolley/Amine-Thermodynamics/issues/424#issuecomment-7358255989).
    - Future-paper scaffolding: `analyses/pz_scoping/` and `analyses/part-ii-route.md`.
  - **Historical pre-rebuild records:** The [MEA parameter bundle archive](MEA_PARAMETER_BUNDLE_ARCHIVE.md) locates the October 2026 A7 MEA adoption and its diagnostics on the pre-retirement tag. The live bundle retains 79 files for runtime and evidence readers. The [September audit](REPOSITORY_AUDIT_2026-09-08.md) records earlier findings.

This repository asks which declared explicit-ion ePC-SAFT model, chemistry, and parameter
record can reproduce source-backed pressure, speciation, calorimetry, and density
observations for aqueous alkanolamines within explicit validity domains while remaining
locally phase-stable. A parameter record may support predictive or downstream claims only
after its numerical, scientific, phase-stability, and independent-comparison gates pass.

## Owners

The installed Engine wheel owns generic equations, equilibrium compilation,
exact derivatives, and parameter-fitting mechanics. Its source repository is
the public [ePC-SAFT repository](https://github.com/tannerpolley/epcsaft),
whose [scientific map](https://github.com/tannerpolley/epcsaft/tree/main/docs/scientific)
locates the equations, decisions, and code. Validation evidence and historical
Engine commits, including `391dfe5d` behind the retained Part I results, are in
[ePC-SAFT Validation](https://github.com/tannerpolley/epcsaft-validation).
Its issues are read-only history.

Amine-Thermodynamics may call those public Engine methods directly to reproduce
an accepted calculation, evaluate MEA observations, and generate retained
tables or figures. Such work records the Engine wheel and method identity,
input and packet identity, and hashes. This upstream-first rule does not ban
direct Engine calculations here.

MEA does not build generic methods in the Engine repository. It requests them
through an Engine issue and adopts them through a pinned wheel.

This repository owns MEA chemistry hypotheses, source translations, data
roles, model selection, the fitting question, validation design, parameter
adoption, and the generation of displays from retained results. It does not copy generic
Engine equations, restore retired APIs, or maintain local generic runtime or
fitting wrappers.

## Scientific map

- **Formulation:** [manuscript formulation](https://github.com/tannerpolley/Publications/tree/main/papers/amine-thermodynamics/sections/epc_saft_equation_of_state.tex) and
  `docs/ePC-SAFT/` describe the selected equations and their literature basis.
- **Methods:** Analysis scripts and the installed `epcsaft` public APIs own executable methods.
  The [manuscript methods section](https://github.com/tannerpolley/Publications/tree/main/papers/amine-thermodynamics/sections/data_methods.tex) reports them.
- **Verification and decisions:** analysis receipts, exact result tables, and
  GitHub issues own numerical evidence and gate outcomes.
- **Source data:** `data/reference/MEA/` and its manifests preserve observations,
  transformations, locators, and hashes.
- **Analyses:** each populated directory under `analyses/` owns one bounded
  reproduction, diagnostic, or retained evidence set.
- **Active workflow & notebooks:** `analyses/amines/` owns the four-amine
  fits, phase-stability searches, display generation and
  [notebook](../../analyses/amines/notebook.qmd). The
  [checked analysis inventory](../../analyses/authority.json) binds the
  canonical Wheel W files under `analyses/amines/results/move/` to the
  defining inputs. The sibling AMP, DEA, MDEA and MEA folders hold earlier
  fits and replays on their original model and pressure bases. The inventory
  names the supporting files still consumed by the notebook, display
  generation, replay, and Publications. It also enrolls
  [piperazine scoping](../../analyses/pz_scoping/) as supporting evidence and
  freezes legacy output roots, including the prototype and historical bundle
  folders.
- **Manuscript & editorial rules:** [Publications/papers/amine-thermodynamics](https://github.com/tannerpolley/Publications/tree/main/papers/amine-thermodynamics) owns the journal source, supplement, submission metadata, editorial style, and slide decks.
- **Bibliography:** Better BibTeX and Zotero Companion (`mea-thermodynamics`) supply authoritative citation metadata to the [manuscript bibliography](https://github.com/tannerpolley/Publications/tree/main/papers/amine-thermodynamics/references.bib).
- **Zotero Companion:** registered project `mea-thermodynamics` (`pse-zotero wiki-context mea-thermodynamics`).

## Established work and remaining questions

Reconciled against this checkout on 8 September 2026. This is the starting map
for research and estimation work; absence of an accepted parameter set does
not mean the method, data search or fitting strategy is unstudied.

| Question | Work already retained | Read before proposing more work |
|---|---|---|
| How should amine ePC-SAFT parameters be estimated? | Literature synthesis, staged neutral/binary/ionic/reactive estimation, observation roles and explicit comparison criteria are documented. | [Scientific plan, §§4–7](PREDICTIVE_MEA_PROGRAM.md); [amine literature synthesis](../ePC-SAFT/amine-epcsaft-model-hierarchy-literature-review.md) |
| What transfers from MDEA to MEA? | Model lineage and parameter provenance distinguish shared methods, common species and MDEA-specific analog seeds. | [Component audit](../ePC-SAFT/full-component-parameter-source-audit.md); Uyan, Wangler, Cleeton and Bülow companions in [the reading shelf](../../literature/README.md) |
| How can MEAH+ and MEACOO- be constrained? | A detailed staged identification plan already uses shared-cation analogs, restricted carbamate correction and coupled density/speciation. Its linked inventory keeps analog densities, bulk MEA densities and derived volumes separate. | [Volumetric evidence and frozen staged plan](../ePC-SAFT/meah-meacoo-volumetric-evidence.md); [exact objectives, active coordinates, scales and multistart settings](https://github.com/tannerpolley/Amine-Thermodynamics/tree/archive/pre-rebuild-3c85ad4fc/analyses/reactive_epcsaft_parameter_evidence/ionic_volumetric_fit_preregistration.json) |
| Which measurement and reaction conventions are known? | Reaction direction, standard-state conversion, source conflicts, aggregate speciation, oxazolidone onset and pressure-pairing limitations have been audited. | [Primary-source audit](../ePC-SAFT/mea-reaction-and-sentinel-primary-source-audit.md); `data/reference/MEA/manifests/` |
| Have neutral and electrostatic choices been studied? | Neutral-family comparisons, CO2–water induced association and Born/permittivity comparisons are retained. Their conclusions belong to the tested parameter/Engine identities. | [Historical parameter evidence](https://github.com/tannerpolley/Amine-Thermodynamics/tree/archive/pre-rebuild-3c85ad4fc/analyses/reactive_epcsaft_parameter_evidence/README.md); [later bundle studies](https://github.com/tannerpolley/Amine-Thermodynamics/blob/archive/mea_parameter_bundle/pre-480-retirement/analyses/mea_parameter_bundle/README.md) |
| Have coupled fits and predictive comparisons been attempted? | Issue 70 retains a supported-negative decision. Later work includes full retained-state dielectric comparison, Born studies, reaction-temperature fitting and holdout access. The May small fit is not the latest evidence. | [Issue 70 decision](https://github.com/tannerpolley/Amine-Thermodynamics/blob/archive/pre-rebuild-3c85ad4fc/analyses/reactive_epcsaft_parameter_evidence/results/issue_70/predictive_mea_parameter_decision.json); [archive ledger](MEA_PARAMETER_BUNDLE_ARCHIVE.md), [archived parameter history](https://github.com/tannerpolley/Amine-Thermodynamics/blob/archive/mea_parameter_bundle/pre-480-retirement/analyses/mea_parameter_bundle/results/parameter-record-history.csv) |
| Which paper, table and retained file sit behind a scored residual or reaction constant? | Jou 1995, Idris 2014 and Böttinger 2008 observations and R4/R5 constants are traced from printed locator to retained file hash and result, with transcription gaps listed; linked Zotero Companion records live in project view `mea-thermodynamics`. | [Evidence map](../../analyses/evidence-map.qmd) |
| Is further F/S or ionic screening new work? | The September audit records completed diagnostics and evaluator v4 correction in another checkout; this checkout retains v3. | [Checkout and result discrepancies](REPOSITORY_AUDIT_2026-09-08.md); reconcile the reported owner-held results before repeating a screen |

### Completed estimation work to reuse

| Retained study | Established outcome | Exact retrieval |
|---|---|---|
| Coupled estimation and independent-assessment designs, July 2026 | Joint pressure/speciation objectives, frozen bounds, grouped partitions, multistart and identification requirements were already specified. | `git show 7953c00:docs/superpowers/specs/2026-07-13-coupled-regression-parameter-promotion-design.md`; companion `2026-07-13-independent-validation-identifiability-design.md` in the same directory |
| Shared ion-size density/speciation fit, 28 July | Stable converged fitting did not establish publishable parameters: pressure errors worsened. Repeating density-only identification is not a new untested strategy. | `git show aaa6384:analyses/phase3/ionic_epcsaft_regression/results/scipy_regression_experiment/experiment_summary.json` |
| Pressure-first screening, August | Parameter directions, conditioning, bounds and loading trends were screened; pressure-only movement did not resolve the fit. | Commit `327e34e`; [retained pressure-first evidence](https://github.com/tannerpolley/Amine-Thermodynamics/tree/archive/pre-rebuild-3c85ad4fc/analyses/reactive_epcsaft_parameter_evidence/pressure_first/) |
| Consolidated predictive comparison, August | Issue 70 returned a supported-negative decision rather than a transferable parameter export. | Commit `0ce3827`; decision linked above |
| Reaction-temperature fitting, September | Retained comparisons improved pressure and heat agreement but barely changed speciation; source-sized reaction corrections did not explain all discrepancies. The later selected vector has separate replay/adoption limitations. | [Archived experiment account and cohort results](https://github.com/tannerpolley/Amine-Thermodynamics/blob/archive/mea_parameter_bundle/pre-480-retirement/analyses/mea_parameter_bundle/results/reaction-temperature-fit/README.md); [September audit](REPOSITORY_AUDIT_2026-09-08.md) |

These are historical findings for their exact configurations, not permission
to rerun retired implementations or substitute their vectors into the current model.

The remaining questions are narrower than “develop an estimation strategy”:

- **Identification evidence:** the volumetric plan records missing counterion/
  transfer uncertainty information and no numerical exact aqueous MEAH+/MEACOO-
  salt-density evidence from its bounded search. Check its source inventory
  before commissioning another search. Existing analog and bulk data are not missing.
- **Model and source applicability:** resolve the documented reaction-domain,
  high-loading chemistry and same-state measurement limitations for the exact
  proposed fit; they are established limitations, not newly discovered topics.
- **Numerical reconciliation:** distinguish the exploratory incumbent, Issue 70
  results and other-checkout corrections by exact inputs and Engine identity.
  A historical unavailable capability is not proof that the current Engine
  lacks it; inspect the pinned capability and current owning work.
- **Independent assessment:** [The archived holdout ledger](https://github.com/tannerpolley/Amine-Thermodynamics/blob/archive/mea_parameter_bundle/pre-480-retirement/analyses/mea_parameter_bundle/results/holdout-evaluations.csv) records previously accessed
  Xu and Kim data. A new untouched comparison cannot be assumed from an old
  “reserved” label. The scientific plan owns the partition rules.
- **Publication/adoption:** the September audit records historical numerical freshness
  and adoption-writer issues. The later A7 adoption and manuscript-use approval
  are linked above; the old certification records retain their own identities.

### Historical retrieval and known documentation defects

The source-lineage review was expanded in commit `48ad7fa` (25 August 2026).
Commit `897bb6e` (10 May 2026) retains the earlier ion-parameter fitting plan and
preliminary fit; use it as history, not the latest result. That plan was removed
from the working tree in `5165fe1`; its absence is a documentation-history
change, not a scientific gap. The volumetric
preregistration references `git show fa09ace9d0185cf59c736fdb6dc5790bfe3e5976:docs/science/mea-coupled-regression-master-plan.md`; that object is not readable
as a tree in this checkout. Some broad history searches also fail on missing
Git trees. Report that retrieval defect explicitly. The local volumetric
synthesis and preregistration remain readable; a broken historical pointer
is not evidence that the plan never existed.

Before declaring a gap, identify the existing decision, its supporting result
or source, and the precise evidence that remains absent or contradictory.
Before repeating a study, state what changed in its question, inputs, method
or evidence. Update the existing owning record when that answer changes.

## Source authority

Authority descends from primary source material and verified locators to
retained observations and transformations, then to immutable calculation
inputs and results, and finally to bounded manuscript claims. Generated plots
and prose are consumers, never upstream evidence.

Issue #70 records a supported negative decision and downstream refusal. Its
raw evidence, exact hashes, and decision record remain authoritative history.
The qualified Kiepe CO2--water induced-association evidence is also retained.
Engine Issue #80 owned that historical method and parameter campaign. Its
no-active-parameter conclusion describes the Issue 70 record, not the later A7
adoption linked above. MEA may reproduce identified inputs through the
installed pinned Engine public callables.

The [8 September 2026 audit](REPOSITORY_AUDIT_2026-09-08.md) describes the
pre-rebuild evaluator v3 checkout. MEA issues #85 and #86 document the v4
start-volume correction and earlier ionic comparisons.
The [scientific plan](PREDICTIVE_MEA_PROGRAM.md) gives the evidence sequence;
GitHub owns task state.

## Source/data adoption

source/data adoption: zotero

Confirmed on 2026-09-29 for [issue #130](https://github.com/tannerpolley/MEA-Thermodynamics/issues/130):
Zotero Companion owns paper briefs and the project reading list. The ignored
`literature/` folder retains full-paper reading copies and their source hashes.
Project scientific syntheses, datasets and analysis results remain with their
existing repository owners.

### Standing research practices

- 2026-10-01 and 2026-12-03. Any Zotero paper may support a claim. Cite project
  folder papers wherever they substantiate the text, and link ideas across
  papers in the Zotero Companion wiki. Refresh the Better BibTeX export,
  Companion wiki, project page, and cited bibliography entries as needed
  under standing approval.
- 2026-10-06. Each analysis notebook shows the current work and results in
  place. Git and record-history files preserve superseded content.
- 2026-12-08. Write exploratory runs to ignored scratch at
  .pse-runs/&lt;study&gt;/&lt;run&gt;/. Keep a compact case table with outcome, residual,
  valid partial values, and refusal cause. Before clearing scratch, retain
  never-integrated case tables and unique diagnostics in approved storage
  outside the repository. Retire integrated runs behind verified archive tags.
  The checked inventory records the exact live files and their uses.
- 2026-10-13. Re-estimate every calibration affected by corrected water
  parameters, source states, or compositions in its original stage before
  later fits consume its values.
- 2026-11-11, 2026-11-12, and 2026-11-26. Assess fits against source
  uncertainty and intended use. Report near-misses with measured errors and
  limits. Recheck whether a blocker prevents the intended calculation or
  only constrains its use. Adopt refits with minor shifts from individual
  rows, and report Engine-build and refit differences without turning
  analyst-selected bands into acceptance gates.
- 2026-11-09 and 2026-11-16. Run numerical campaigns with `agent-heavy`,
  size pools from `AGENT_HEAVY_CORES` (three per heavy job), set
  `OMP_NUM_THREADS=1` for workers, and set timeouts. Profile and correct
  multi-hour campaign steps before launching (for example, reuse evaluations,
  deduplicate work, or bisect a bracket).
- 2026-11-26. Numerical closure tolerances are conventions. Accept closure
  at an established precision floor, such as a root bracketed by adjacent
  representable densities, and record the observed residual.
  [Issue #441, amendment 3](https://github.com/tannerpolley/Amine-Thermodynamics/issues/441).

## Claim boundaries

Historical fixed-parameter calculations may support only statements about the
observed behavior of those exact calculations. They do not establish an active
parameter set, predictive validity, independent validation, or transfer to a
process model. Predictive and downstream claims require the declared gates,
complete failure accounting, exact plotted rows, parameter and Engine
identity, uncertainty treatment, and an accepted immutable packet.

## Glossary

This glossary fixes the terms used when planning and evaluating the MEA–H₂O–CO₂ model. Detailed equations, data contracts, implementation plans, and project status belong in their owner documents rather than here.

### Predictive reactive VLE

A coupled equilibrium calculation in which liquid reaction/speciation and liquid–vapor phase equilibrium are solved together. Neutral CO₂, H₂O, and MEA may enter the vapor phase; charged species remain liquid-only. A predictive claim requires evaluation on campaign-blocked data not used to select the model or parameters.

### Homogeneous reactive tracer

A fixed-temperature, fixed-pressure, single-liquid-phase equilibrium calculation used to verify reaction, activity, source-reference, derivative, and numerical contracts. It is an intermediate diagnostic and is not reactive VLE evidence.

### Reactive bubble state

A coupled reacting-liquid and vapor equilibrium state at prescribed temperature and liquid feed or composition, with bubble pressure and equilibrium vapor composition among the solved outputs.

### Admissible observation

A source-verified measurement with explicit identity, units, composition basis, uncertainty or declared residual scale, provenance, and leakage group. Quarantined, model-derived, unresolved-basis, duplicate-derived, and unbounded censored values are not admissible regression observations.

### Candidate observation

A source-traceable measurement whose identity and campaign block are known but which still lacks one or more execution requirements, such as a residual scale, declared pressure basis and units, model-domain admission, or immutable Data-packet binding. Candidate observations may be partitioned for planning but may not be scored or fitted.

### Campaign block

The smallest group of observations that must remain together during model assessment because the rows share a source, apparatus, prepared stock, calibration, temperature series, or derived quantities.

### Campaign-blocked cross-validation

Model and parameter selection performed by holding out complete campaign blocks. It estimates transfer across experiments without pretending that correlated rows are independent.

### All-data refit

The final parameter estimation performed after the model form is frozen, using every admissible in-domain observation. Its residuals describe calibration quality, not independent prediction.

### Model configuration

One declarative combination of neutral polar physics, association topology, dielectric formulation, and Born correction. Each configuration has an immutable identity so comparisons do not depend on informal labels such as M0–M5.

### Promoted parameter set

The single parameter set accepted for scientific use after numerical, identifiability, campaign-blocked assessment, domain, provenance, and immutable-file identity checks pass. Alternative fits remain comparison evidence.

### Application curation

MEA-owned decisions about species, reactions, source rows, measurement roles, units and bases, campaign blocks, residual policies, fit stages, and scientific acceptance.

### Materialized Data packet

The immutable, hash-addressed snapshot of MEA-curated inputs consumed by the unified ePC-SAFT Engine. Runtime code never discovers or imports a sibling repository to obtain it.

## Prose avoid rules

Return undiagnosed numerical failures to the investigator before reporting
a manuscript result (owner decision 2026-11-25, #429). The
[Publications editorial style](https://github.com/tannerpolley/Publications/tree/main/papers/amine-thermodynamics/STYLE.md) records the manuscript wording rules.
