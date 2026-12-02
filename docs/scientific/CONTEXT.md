# Scientific context

repository role: analysis

## Agent role

agent role: chemical engineer specializing in electrolyte thermodynamics and reactive CO2 absorption in aqueous amines

## Question and intended use

State the scientific question, intended decision or use, and the domain in which conclusions may apply.

## Owners

Name the accountable owners for the scientific question, source data, model,
analysis, and writing.

## Glossary

Every project term has a meaning and a source. Mark a missing source as
`sourceless` for later review; do not invent a source during Setup.

| Term | Meaning | Source | Scope |
|---|---|---|---|

## Prose avoid rules

Use one row per confirmed repository-specific preference. Scopes are
repository-relative POSIX globs; separate multiple scopes or exceptions with
semicolons. Keep personal preferences in `~/.config/cse/config.toml`.

| Avoid | Prefer | Meaning | Scope | Exceptions | Evidence |
|---|---|---|---|---|---|
| provisional | the diagnosed result, or return the failure to the investigator | Marks a numerical non-result; write it only after its record meets fix-before-a-negative-disposition, and add the exact excepted phrase here with that record | docs/scientific/latex/main.tex; docs/scientific/latex/supplement.tex; docs/scientific/latex/sections/*.tex; docs/scientific/latex/tables/*.tex; docs/scientific/latex/submission/* |  | Owner decision 2026-11-25 (#429): an undiagnosed numerical failure is a blocker, not manuscript content |
| undecided | the diagnosed result, or return the failure to the investigator | Marks a numerical non-result; write it only after its record meets fix-before-a-negative-disposition, and add the exact excepted phrase here with that record | docs/scientific/latex/main.tex; docs/scientific/latex/supplement.tex; docs/scientific/latex/sections/*.tex; docs/scientific/latex/tables/*.tex; docs/scientific/latex/submission/* |  | Owner decision 2026-11-25 (#429): an undiagnosed numerical failure is a blocker, not manuscript content |
| unresolved | the diagnosed result, or return the failure to the investigator | Marks a numerical non-result; write it only after its record meets fix-before-a-negative-disposition, and add the exact excepted phrase here with that record | docs/scientific/latex/main.tex; docs/scientific/latex/supplement.tex; docs/scientific/latex/sections/*.tex; docs/scientific/latex/tables/*.tex; docs/scientific/latex/submission/* |  | Owner decision 2026-11-25 (#429): an undiagnosed numerical failure is a blocker, not manuscript content |
| could not be evaluated | the diagnosed result, or return the failure to the investigator | Marks a numerical non-result; write it only after its record meets fix-before-a-negative-disposition, and add the exact excepted phrase here with that record | docs/scientific/latex/main.tex; docs/scientific/latex/supplement.tex; docs/scientific/latex/sections/*.tex; docs/scientific/latex/tables/*.tex; docs/scientific/latex/submission/* |  | Owner decision 2026-11-25 (#429): an undiagnosed numerical failure is a blocker, not manuscript content |
| evaluable | the diagnosed result, or return the failure to the investigator | Marks a numerical non-result; write it only after its record meets fix-before-a-negative-disposition, and add the exact excepted phrase here with that record | docs/scientific/latex/main.tex; docs/scientific/latex/supplement.tex; docs/scientific/latex/sections/*.tex; docs/scientific/latex/tables/*.tex; docs/scientific/latex/submission/* |  | Owner decision 2026-11-25 (#429): an undiagnosed numerical failure is a blocker, not manuscript content |
| did not finish | the diagnosed result, or return the failure to the investigator | Marks a numerical non-result; write it only after its record meets fix-before-a-negative-disposition, and add the exact excepted phrase here with that record | docs/scientific/latex/main.tex; docs/scientific/latex/supplement.tex; docs/scientific/latex/sections/*.tex; docs/scientific/latex/tables/*.tex; docs/scientific/latex/submission/* |  | Owner decision 2026-11-25 (#429): an undiagnosed numerical failure is a blocker, not manuscript content |
| unfinished | the diagnosed result, or return the failure to the investigator | Marks a numerical non-result; write it only after its record meets fix-before-a-negative-disposition, and add the exact excepted phrase here with that record | docs/scientific/latex/main.tex; docs/scientific/latex/supplement.tex; docs/scientific/latex/sections/*.tex; docs/scientific/latex/tables/*.tex; docs/scientific/latex/submission/* |  | Owner decision 2026-11-25 (#429): an undiagnosed numerical failure is a blocker, not manuscript content |
| refused | the diagnosed result, or return the failure to the investigator | Marks a numerical non-result; write it only after its record meets fix-before-a-negative-disposition, and add the exact excepted phrase here with that record | docs/scientific/latex/main.tex; docs/scientific/latex/supplement.tex; docs/scientific/latex/sections/*.tex; docs/scientific/latex/tables/*.tex; docs/scientific/latex/submission/* |  | Owner decision 2026-11-25 (#429): an undiagnosed numerical failure is a blocker, not manuscript content |
| not converged | the diagnosed result, or return the failure to the investigator | Marks a numerical non-result; write it only after its record meets fix-before-a-negative-disposition, and add the exact excepted phrase here with that record | docs/scientific/latex/main.tex; docs/scientific/latex/supplement.tex; docs/scientific/latex/sections/*.tex; docs/scientific/latex/tables/*.tex; docs/scientific/latex/submission/* |  | Owner decision 2026-11-25 (#429): an undiagnosed numerical failure is a blocker, not manuscript content |
| did not converge | the diagnosed result, or return the failure to the investigator | Marks a numerical non-result; write it only after its record meets fix-before-a-negative-disposition, and add the exact excepted phrase here with that record | docs/scientific/latex/main.tex; docs/scientific/latex/supplement.tex; docs/scientific/latex/sections/*.tex; docs/scientific/latex/tables/*.tex; docs/scientific/latex/submission/* |  | Owner decision 2026-11-25 (#429): an undiagnosed numerical failure is a blocker, not manuscript content |

Leave the table without data rows when the repository has no confirmed scoped
terminology rules; do not invent a preference during Setup.

## Scientific map

- Formulation: `docs/scientific/formulation.md` when enabled
- Methods: `docs/scientific/methods.md` when enabled
- Verification, validation, and uncertainty: `docs/scientific/evidence.md` when enabled
- Scientific decisions: `docs/scientific/decisions/` when enabled
- Analyses and notebooks: root `analyses/<short-id>/`
- Manuscript sources: `docs/scientific/latex/` when writing is enabled
- Bibliography: `docs/scientific/latex/references.bib` when writing is enabled
- Zotero Companion: record the configured capability and project collection,
  or state that no Companion authority is configured

## Source authority

Name the source hierarchy and exact location of project-approved equations, parameters, data, reference cases, and tolerances.

## Source/data adoption

source/data adoption: zotero

Confirmed on 2026-09-29 for [issue #130](https://github.com/tannerpolley/MEA-Thermodynamics/issues/130):
Zotero Companion owns paper briefs and the project reading list. The ignored
`literature/` folder retains full-paper reading copies and their source hashes.
Project scientific syntheses, datasets and analysis results remain with their
existing repository owners.

## Local Snakemake workflow adoption

The owner chose Snakemake for all 11 populated top-level analyses on 2026-09-29 in
[issue #131](https://github.com/tannerpolley/MEA-Thermodynamics/issues/131).
This records adoption; Snakemake workflows have not yet been installed here.

| Analysis | Owner decision |
|---|---|
| `analyses/enrtl_historical_evidence/` | Adopt |
| [analyses/enrtl_six_species_ideal_comparison/](https://github.com/tannerpolley/Amine-Thermodynamics/tree/archive/pre-rebuild-3c85ad4fc/analyses/enrtl_six_species_ideal_comparison/) | Adopt |
| `analyses/film_chemistry_work_package_a/` | Adopt |
| [analyses/historical_fixed_parameter_epcsaft_evaluation/](https://github.com/tannerpolley/Amine-Thermodynamics/tree/archive/pre-rebuild-3c85ad4fc/analyses/historical_fixed_parameter_epcsaft_evaluation/) | Adopt |
| [analyses/ideal_reaction_equilibrium/](https://github.com/tannerpolley/Amine-Thermodynamics/tree/archive/pre-rebuild-3c85ad4fc/analyses/ideal_reaction_equilibrium/) | Adopt |
| `analyses/mea_parameter_bundle/` | Adopt |
| [analyses/neutral_pcsaft_pressure_reference/](https://github.com/tannerpolley/Amine-Thermodynamics/tree/archive/pre-rebuild-3c85ad4fc/analyses/neutral_pcsaft_pressure_reference/) | Adopt |
| [analyses/paper_validation/](https://github.com/tannerpolley/Amine-Thermodynamics/tree/archive/pre-rebuild-3c85ad4fc/analyses/paper_validation/) | Adopt |
| [analyses/reactive_epcsaft_parameter_evidence/](https://github.com/tannerpolley/Amine-Thermodynamics/tree/archive/pre-rebuild-3c85ad4fc/analyses/reactive_epcsaft_parameter_evidence/) | Adopt |
| [analyses/six_species_solubility_reference/](https://github.com/tannerpolley/Amine-Thermodynamics/tree/archive/pre-rebuild-3c85ad4fc/analyses/six_species_solubility_reference/) | Adopt |
| [analyses/speciation_evidence_harmonization/](https://github.com/tannerpolley/Amine-Thermodynamics/tree/archive/pre-rebuild-3c85ad4fc/analyses/speciation_evidence_harmonization/) | Adopt |

Implement each workflow around its existing scientific scope and retained
inputs. Historical records remain historical, and deferred calculations remain
deferred. Follow the installed CSE Snakemake reference: `calculate` runs only
the authorized study; `present` reads verified retained results and rebuilds
presentation without running a model. Adoption does not authorize a numerical
campaign, parameter promotion, or use of an unqualified Engine wheel.

The top-level choices apply to their nested analyses and report pages. They replace the earlier blanket deferral.

## Claim boundaries

State supported uses, excluded phenomena, validity limits, and unresolved scientific questions.

## Retained source records

### `docs/scientific/CONTEXT.md`

# MEA thermodynamics domain language

This glossary fixes the terms used when planning and evaluating the MEA–H₂O–CO₂ model. Detailed equations, data contracts, implementation plans, and project status belong in their owner documents rather than here.

## Predictive reactive VLE

A coupled equilibrium calculation in which liquid reaction/speciation and liquid–vapor phase equilibrium are solved together. Neutral CO₂, H₂O, and MEA may enter the vapor phase; charged species remain liquid-only. A predictive claim requires evaluation on campaign-blocked data not used to select the model or parameters.

## Homogeneous reactive tracer

A fixed-temperature, fixed-pressure, single-liquid-phase equilibrium calculation used to verify reaction, activity, source-reference, derivative, and numerical contracts. It is an intermediate diagnostic and is not reactive VLE evidence.

## Reactive bubble state

A coupled reacting-liquid and vapor equilibrium state at prescribed temperature and liquid feed or composition, with bubble pressure and equilibrium vapor composition among the solved outputs.

## Admissible observation

A source-verified measurement with explicit identity, units, composition basis, uncertainty or declared residual scale, provenance, and leakage group. Quarantined, model-derived, unresolved-basis, duplicate-derived, and unbounded censored values are not admissible regression observations.

## Candidate observation

A source-traceable measurement whose identity and campaign block are known but which still lacks one or more execution requirements, such as a residual scale, declared pressure basis and units, model-domain admission, or immutable Data-packet binding. Candidate observations may be partitioned for planning but may not be scored or fitted.

## Campaign block

The smallest group of observations that must remain together during model assessment because the rows share a source, apparatus, prepared stock, calibration, temperature series, or derived quantities.

## Campaign-blocked cross-validation

Model and parameter selection performed by holding out complete campaign blocks. It estimates transfer across experiments without pretending that correlated rows are independent.

## All-data refit

The final parameter estimation performed after the model form is frozen, using every admissible in-domain observation. Its residuals describe calibration quality, not independent prediction.

## Model configuration

One declarative combination of neutral polar physics, association topology, dielectric formulation, and Born correction. Each configuration has an immutable identity so comparisons do not depend on informal labels such as M0–M5.

## Promoted parameter set

The single parameter set accepted for scientific use after numerical, identifiability, campaign-blocked assessment, domain, provenance, and immutable-file identity checks pass. Alternative fits remain comparison evidence.

## Application curation

MEA-owned decisions about species, reactions, source rows, measurement roles, units and bases, campaign blocks, residual policies, fit stages, and scientific acceptance.

## Materialized Data packet

The immutable, hash-addressed snapshot of MEA-curated inputs consumed by the unified ePC-SAFT Engine. Runtime code never discovers or imports a sibling repository to obtain it.

### `docs/scientific/docs/scientific/CONTEXT.md`

# Aqueous amine ePC-SAFT scientific context

- Status: authoritative repository definition under ePC-SAFT Governance D-038 (reconciled 2026-12-02)
- Scope: reactive $\text{CO}_2$ absorption thermodynamics in four aqueous alkanolamines — MEA (primary), DEA (secondary), MDEA (tertiary), and AMP (sterically hindered primary) — on one fixed, salt-anchored explicit-ion ePC-SAFT base, plus downstream process/column interfaces and follow-on amine/blend scoping (`PZ`, binary blends).
- Current publication & parameter status (2026-12-02):
  - **Submitted manuscript:** *Modeling $\text{CO}_2$ solubility in aqueous alkanolamine solutions with ePC-SAFT*, submitted to *Fluid Phase Equilibria* (tag `fpe-submitted-2026-11-30`, Zenodo deposit DOI `10.5281/zenodo.24623748`; metadata in `docs/scientific/latex/submission_metadata.yml`, standing editorial rules in `docs/scientific/writing/STYLE.md`).
  - **Active pipeline & reported models:** `analyses/amines/` (`run.py`, `fit.py`, `phase.py`, `properties.py`, `displays.py`, `notebook.qmd`) owns the current four-amine calibrations and phase-stability searches under `analyses/amines/results/move/{mea,dea,mdea,amp}/reported/`, fitted on Engine wheel W (`epcsaft` commit `c8867574`, SHA-256 `48309bb7…`). `pyproject.toml` and `uv.lock` pin Engine `38fba6d4` (SHA-256 `9a87674e…`), which replays the fits without material change (`analyses/amines/results/shared/wheel-qualification-38fba6d4/README.md`). Verify manuscript tables/figures with `uv run --locked python -m analyses.amines.displays --check`.
  - **Active post-submission tracks:**
    - `#451`: tangent-plane stability schematic figure (`docs/scientific/latex/figures/tangent-plane-stability.tex` → `figures/generated/tangent-plane-stability.pdf`) for the FPE revision.
    - `#450`: MEA rich-loading/stripper prototypes under `analyses/amines/results/prototype/{mea-rich-stripper,mea-loading-error,mea-wide-bounds,mea-r4}/` and `docs/scientific/research/mea-vle-reconciliation.md`; fitting stopped at `PAS′` after independent `pse:review` (`7ea696bfa`, Verdict: Approve), kept open pending `MEA-Absorption-Column` #114 film retest. Prototypes do not alter reported parameters or the manuscript.
    - `#424`: transfer-claim control refits (`analyses/amines/results/move/shared/transfer-control/`; 9 arms, the 3 searches left open on `c8867574` closed on `38fba6d4`; transfer holds for DEA, fails for MDEA, and the AMP release is not admissible; awaits independent review).
    - Future-paper scaffolding: `analyses/pz_scoping/` and `analyses/part-ii-route.md`.
  - **Historical pre-rebuild records:** `analyses/mea_parameter_bundle/` (October 2026 A7 MEA adoption) and the 8 September 2026 audit (`REPOSITORY_AUDIT_2026-09-08.md`) are retained as historical provenance only and are superseded for active work by `analyses/amines/`.

## Question and intended use

This repository asks which declared explicit-ion ePC-SAFT model, chemistry, and parameter
record can reproduce source-backed pressure, speciation, calorimetry, and density
observations for aqueous alkanolamines within explicit validity domains while remaining
locally phase-stable. A parameter record may support predictive or downstream claims only
after its numerical, scientific, phase-stability, and independent-comparison gates pass.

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
| Have neutral and electrostatic choices been studied? | Neutral-family comparisons, CO2–water induced association and Born/permittivity comparisons are retained. Their conclusions belong to the tested parameter/Engine identities. | [Historical parameter evidence](https://github.com/tannerpolley/Amine-Thermodynamics/tree/archive/pre-rebuild-3c85ad4fc/analyses/reactive_epcsaft_parameter_evidence/README.md); [later bundle studies](../../analyses/mea_parameter_bundle/README.md) |
| Have coupled fits and predictive comparisons been attempted? | Issue 70 retains a supported-negative decision. Later work includes full retained-state dielectric comparison, Born studies, reaction-temperature fitting and holdout access. The May small fit is not the latest evidence. | [Issue 70 decision](../../analyses/reactive_epcsaft_parameter_evidence/results/issue_70/predictive_mea_parameter_decision.json); [working notebook](../../analyses/mea_parameter_bundle/notebook.qmd); [parameter history](../../analyses/mea_parameter_bundle/results/parameter-record-history.csv) |
| Which paper, table and retained file sit behind a scored residual or reaction constant? | Jou 1995, Idris 2014 and Böttinger 2008 observations and R4/R5 constants are traced from printed locator to retained file hash and result, with transcription gaps listed; linked Zotero Companion records live in project view `mea-thermodynamics`. | [Evidence map](../../analyses/evidence-map.qmd) |
| Is further F/S or ionic screening new work? | The September audit records completed diagnostics and evaluator v4 correction in another checkout; this checkout retains v3. | [Checkout and result discrepancies](REPOSITORY_AUDIT_2026-09-08.md); reconcile the reported owner-held results before repeating a screen |

### Completed estimation work to reuse

| Retained study | Established outcome | Exact retrieval |
|---|---|---|
| Coupled estimation and independent-assessment designs, July 2026 | Joint pressure/speciation objectives, frozen bounds, grouped partitions, multistart and identification requirements were already specified. | `git show 7953c00:docs/superpowers/specs/2026-07-13-coupled-regression-parameter-promotion-design.md`; companion `2026-07-13-independent-validation-identifiability-design.md` in the same directory |
| Shared ion-size density/speciation fit, 28 July | Stable converged fitting did not establish publishable parameters: pressure errors worsened. Repeating density-only identification is not a new untested strategy. | `git show aaa6384:analyses/phase3/ionic_epcsaft_regression/results/scipy_regression_experiment/experiment_summary.json` |
| Pressure-first screening, August | Parameter directions, conditioning, bounds and loading trends were screened; pressure-only movement did not resolve the fit. | Commit `327e34e`; [retained pressure-first evidence](https://github.com/tannerpolley/Amine-Thermodynamics/tree/archive/pre-rebuild-3c85ad4fc/analyses/reactive_epcsaft_parameter_evidence/pressure_first/) |
| Consolidated predictive comparison, August | Issue 70 returned a supported-negative decision rather than a transferable parameter export. | Commit `0ce3827`; decision linked above |
| Reaction-temperature fitting, September | Retained comparisons improved pressure and heat agreement but barely changed speciation; source-sized reaction corrections did not explain all discrepancies. The later selected vector has separate replay/adoption limitations. | [Experiment account and cohort results](../../analyses/mea_parameter_bundle/results/reaction-temperature-fit/README.md); [September audit](REPOSITORY_AUDIT_2026-09-08.md) |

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
- **Independent assessment:** `holdout-evaluations.csv` records previously accessed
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
preregistration references `fa09ace9d0185cf59c736fdb6dc5790bfe3e5976` and
`docs/science/mea-coupled-regression-master-plan.md`; that object is not readable
as a tree in this checkout. Some broad history searches also fail on missing
Git trees. Report that retrieval defect explicitly. The local volumetric
synthesis and preregistration remain readable; a broken historical pointer
is not evidence that the plan never existed.

Before declaring a gap, identify the existing decision, its supporting result
or source, and the precise evidence that remains absent or contradictory.
Before repeating a study, state what changed in its question, inputs, method
or evidence. Update the existing owning record when that answer changes.

## Scientific map

- **Formulation:** `docs/scientific/latex/sections/epc_saft_equation_of_state.tex` and
  `docs/ePC-SAFT/` describe the selected equations and their literature basis.
- **Methods:** `docs/scientific/latex/sections/data_methods.tex`, analysis scripts, and the
  installed `epcsaft` public APIs own executable methods.
- **Verification and decisions:** analysis receipts, exact result tables, and
  GitHub issues own numerical evidence and gate outcomes.
- **Source data:** `data/reference/MEA/` and its manifests preserve observations,
  transformations, locators, and hashes.
- **Analyses:** each populated directory under `analyses/` owns one bounded
  reproduction, diagnostic, or retained evidence set.
- **Active pipeline & notebooks:** `analyses/amines/` owns the four-amine (MEA, DEA, MDEA, AMP) fits, phase-stability searches, display generation (`displays.py`), and `analyses/amines/notebook.qmd`. Historical pre-rebuild notebooks (`analyses/mea_parameter_bundle/notebook.qmd`, `analyses/enrtl_six_species_ideal_comparison/notebook.qmd`) remain archived context and do not supersede `analyses/amines/`.
- **Manuscript & editorial rules:** the CAS journal source is `docs/scientific/latex/main.tex` (with `supplement.tex`, `submission_metadata.yml`, and standing editorial decisions in `docs/scientific/writing/STYLE.md`).
- **Bibliography:** `docs/scientific/latex/references.bib` (plus `transfer_sources.bib`); Better BibTeX / Zotero Companion (`mea-thermodynamics`) remain the upstream citation sources.

## Calculation ownership

The installed Engine wheel owns generic equations, equilibrium compilation,
exact derivatives, and parameter-fitting mechanics. Its source repository is
the public `tannerpolley/epcsaft`, checked out at
`/home/tnnrpolley21/Workspaces/Engineering/epcsaft`. Its owner map is at
`/home/tnnrpolley21/Workspaces/Engineering/epcsaft/docs/scientific/README.md`
and `/home/tnnrpolley21/Workspaces/Engineering/epcsaft/docs/scientific/CONTEXT.md`;
accepted decisions are in `docs/scientific/decisions/`, budgets in
`ARCHITECTURE.yaml` and `docs/scientific/code-budgets.md`, equations in
`engine/docs/equations.md`, algorithms in `engine/docs/science/algorithms.md`,
plans in `tannerpolley/epcsaft` issues, code in `engine/native/<layer>/` and
`engine/src/epcsaft/`, and tests in `engine/tests/`. Validation evidence and
historical Engine commits, including `391dfe5d` behind the retained Part I results, are in
`tannerpolley/epcsaft-validation` (formerly the private `tannerpolley/ePC-SAFT`),
whose issues are read-only history.

Amine-Thermodynamics may call those public Engine methods directly to reproduce
an accepted calculation, evaluate MEA observations, and generate retained
tables or figures. Such work records the Engine wheel and method identity,
input and packet identity, and hashes. This upstream-first rule does not ban
direct Engine calculations here.

MEA does not build generic methods in the Engine repository. It requests them
through an Engine issue and adopts them through a pinned wheel.

This repository owns MEA chemistry hypotheses, source translations, data
roles, model selection, the fitting question, validation design, parameter
adoption, scientific figures, and the manuscript. It does not copy generic
Engine equations, restore retired APIs, or maintain local generic runtime or
fitting wrappers.

## Source and evidence authority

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

The [8 September 2026 audit](REPOSITORY_AUDIT_2026-09-08.md) records a checkout
boundary: this branch still uses shared evaluator v3, while MEA Issues #85/#86
report a reviewed v4 start-volume correction and completed ionic comparison
in another checkout. Those reports retain the exploratory incumbent; they do
not authorize parameter adoption or certify this branch's numerical outputs.
The [scientific plan](PREDICTIVE_MEA_PROGRAM.md) gives the evidence sequence;
GitHub owns task state.

## Claim boundary

Historical fixed-parameter calculations may support only statements about the
observed behavior of those exact calculations. They do not establish an active
parameter set, predictive validity, independent validation, or transfer to a
process model. Predictive and downstream claims require the declared gates,
complete failure accounting, exact plotted rows, parameter and Engine
identity, uncertainty treatment, and an accepted immutable packet.
