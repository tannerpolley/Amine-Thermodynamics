# MEA qualification for an absorber, stripper and cross-exchanger

Fit A (P0), PAS and PAS′ each closed 360 reactive bubble states from 303.15
through 393.15 K. The model's reaction data cap the usable test interval at
393.15 K. All three sets explicitly refused the 36 requested states at 403.15 K
because the R2 correlation ends at 393.15 K. Investigating a 403.15 K reboiler
requires reaction evidence and a model declaration for that temperature.

The column input files bind the exact selected Fit A endpoint, PAS coordinates,
or PAS′ coordinates to the locked Engine
`38fba6d496b64f932c3235359f86fc4ffa7393cf`. All results here evaluate fixed
endpoints. The candidate sets remain available for standalone MEA process
comparisons pending the adoption decision.
[Fit A endpoint](../../move/mea/reported/fit/selection.json) · [PAS coordinates](../mea-rich-stripper/parameters.csv) · [PAS′ coordinates](../mea-loading-error/parameters.csv)

## Operating-envelope check

The feed has one mol analytical MEA, 0.05–0.60 mol CO₂ in steps of 0.05, and
water set by the unloaded mass fraction of MEA (0.25, 0.30 or 0.35). Each
10 K temperature step starts independently. The Engine solves the pressure
with a reacting liquid and an incipient vapor containing CO₂, MEA and water.
The reaction references use 100 kPa. The check uses the declared
10⁻¹⁰ equilibrium-row tolerance, elemental and charge balance, composition
normalization, positive species in each phase's support, positive
pressure–density derivatives, and a denser liquid than vapor. The Engine
computes the system enthalpy on the same reactive standard-state convention
used for the equilibrium. For this feed basis its units are J/mol analytical
MEA.

| MEA set | Closed / requested | Largest equilibrium residual | Bubble pressure at 30 wt% MEA, kPa | Liquid density at 30 wt% MEA, kg/m³ |
| --- | ---: | ---: | ---: | ---: |
| P0 | 360 / 396 | 8.60 × 10⁻¹³ | 3.715–1,256.9 | 960.5–1,129.9 |
| PAS | 360 / 396 | 8.71 × 10⁻¹³ | 3.719–1,588.7 | 960.9–1,150.3 |
| PAS′ | 360 / 396 | 8.69 × 10⁻¹³ | 3.718–1,625.3 | 960.9–1,150.6 |

At each endpoint, pCO₂ rose across all 330 adjacent loading pairs and all
324 adjacent temperature pairs that closed. Reactive liquid enthalpy also rose
across those 324 temperature pairs. These tests compare sampled nodes. Pressure
ranges are extrema of bubble points, and actual process liquid pressure
depends on the equipment. The inherited Engine parameter document issues
domain warnings below 313.15 K and above 353.15 K. Those successful numerical
evaluations include extrapolation relative to the EOS parameter record's
working interval. The calculations establish numerical behavior under the
stated model and leave experimental prediction, transport, and exchanger
and reboiler duties for dedicated downstream assessment.
[Fit A states](process-P0.json.gz) · [PAS states](process-PAS.json.gz) · [PAS′ states](process-PAS-prime.json.gz)

## Engine replay

Each replay uses the selected E endpoint, all 417 retained objective rows,
their stored weights, and the exact source analytical feed for each pressure
row. PAS′ includes both retained and GC-first loading conventions in the
pressure check and uses GC-first coordinates for its fitted Jou rows. The
differences are absolute relative differences from wheel `c8867574`. The
sum is evaluated from the replayed weighted residuals. Every objective and
pressure row met its equilibrium tolerance.

| Set | Retained objective | Objective relative difference | Pressure predictions replayed | Maximum pressure relative difference |
| --- | ---: | ---: | ---: | ---: |
| PAS | 254.184857971430 | 1.48 × 10⁻¹⁴ | 202 | 2.59 × 10⁻¹³ |
| PAS′ | 237.689770338752 | 3.16 × 10⁻¹⁴ | 404 | 2.49 × 10⁻¹³ |

[Fit A locked-wheel replay](../../shared/wheel-qualification-38fba6d4/mea.json.gz) · [PAS replay](replay-PAS.json.gz) · [PAS′ replay](replay-PAS-prime.json.gz)

## Finite phase searches

The reported protocol has a 2,484-state grid containing 15–45 wt% MEA stocks,
313.15–393.15 K, loading 10⁻⁵–0.60 mol/mol, and pressure ratios of 1.05, 1.5
or 3 relative to the endpoint-specific bubble pressure. The measured protocol
retains the 321 requested source pressures and analytical feeds, with parent
topology selected from the bubble pressure and with the 6,121 registered
witnesses and an ion-rich trial. A second pass verifies the native optimized
trial completion and reuses the supplied-trial counts when the parent
reproduces exactly. Measured requests span 293.15–393.15 K, 0.00333–0.6965 mol/mol and
6.612–3,000 kPa. The 162-state census spans 313.15–393.15 K, loading
10⁻⁵–0.60 mol/mol and 3.206–1,680.5 kPa at its fixed stock, with one-liquid
and liquid–vapor parent calculations.
The P0 locked-wheel replay contains the original protocol counts and the
reported phase folder holds the detailed finite-search records.
[P0 locked-wheel replay](../../shared/wheel-qualification-38fba6d4/mea.json.gz) · [Reported phase folder](../../move/mea/reported/phase)

The additional stripper screen uses 25, 30 and 35 wt% MEA, 353.15–403.15 K
in 10 K steps, 0.05–0.60 mol/mol in 0.05 steps and pressures 1.05 and 3 times
the bubble pressure. The 403.15 K requests are challenge points outside the
reaction range. A finite no-descent result means the converged parent and
the evaluated trial bank furnished no resolved descent at that sampled state.

Each entry gives the number of converged states with no resolved descent.

| Set | Reported grid | Measured pressures | Census | Stripper extension through 393.15 K | Unavailable at 403.15 K |
| --- | ---: | ---: | ---: | ---: | ---: |
| P0 | 2,484 | 321 | 162 | 360 | 72 |
| PAS | 2,484 | 321 | 162 | 360 | 72 |
| PAS′ | 2,484 | 321 | 162 | 360 | 72 |

There were zero resolved descents and zero numerically undecided states for
each endpoint. All 72 unavailable phase states per set fell outside the
reaction domain at the first R2 correlation call, before the
Engine could construct a reference bubble pressure. The lower-temperature
extension states completed at both pressure ratios.

- Fit A extension. [Ledger](phase-P0-extension.json.gz)
- PAS finite searches. [Grid index](phase-PAS-grid.json.gz) · [Measured](phase-PAS-measured.json.gz) · [Measured completion](phase-PAS-measured-completion.json.gz) · [Census](phase-PAS-census.json.gz) · [Extension](phase-PAS-extension.json.gz)
- PAS′ finite searches. [Grid index](phase-PAS-prime-grid.json.gz) · [Measured](phase-PAS-prime-measured.json.gz) · [Measured completion](phase-PAS-prime-measured-completion.json.gz) · [Census](phase-PAS-prime-census.json.gz) · [Extension](phase-PAS-prime-extension.json.gz)

## DEA and AMP donor sensitivity

DEA retains its six fitted coordinates. Substituting PAS or PAS′ rescales
the fixed DEACOO⁻ diameter from 6.02834 Å to 6.41424 or 6.43355 Å using the
reported segment-volume rule. It also substitutes the carbamate dispersion
energy divided by Boltzmann's constant and shifts the bicarbonate–DEAH⁺
interaction from +1 to −1. DEA retains its fitted carbamate–water interaction.

AMP inherits the MEA carbamate dispersion energy and carbamate–water
interaction. The donor dispersion energy shifts from 203.871 K to 220.279
or 216.394 K, and the interaction from −0.166058 to −0.023143 or −0.025908
for PAS and PAS′, respectively. The MEA carbamate diameter supplies the
lower bound for the fitted AMP carbamate diameter. The reported 5.20020 Å
value falls 0.33289 Å below the PAS bound and 0.34954 Å below the PAS′ bound.
Both the strictly fixed, below-bound diameter and the smallest bound-feasible
diameter were tested.

| Transfer evaluation | P0 donor | PAS donor | PAS′ donor |
| --- | ---: | ---: | ---: |
| DEA fitted objective, 108 rows | 2.608 | 248.611 | 246.377 |
| DEA fitted CO₂ partial pressure AARD, 58 rows | 14.71% | 54.31% | 53.60% |
| AMP fitted objective, 214 rows, fixed diameters | 74.928 | 150.405 | 154.641 |
| AMP fitted total pressure AARD, 131 rows, fixed diameters | 8.89% | 9.55% | 9.58% |
| AMP fitted objective, at donor diameter floor | 74.928 | 215.760 | 228.193 |
| AMP fitted total pressure AARD, at donor diameter floor | 8.89% | 9.93% | 10.00% |

All 299 DEA and 270 AMP fitted and comparison rows returned predictions in each donor case.
The DEA increase came primarily from partial pressure. AMP’s amount-ratio
objective rose from 1.87 to 77.78 with PAS and 82.01 with PAS′ at fixed
diameter, while its pressure contribution moved by less than 0.5 objective
units. A coupled four-amine substitution would require new
DEA and AMP fits and qualification on the new donor. A standalone MEA export
can coexist with the paper's original Fit A donor. [DEA prediction results](transfer-dea.json.gz) · [AMP prediction results](transfer-amp.json.gz)

## Column handoff and reproduction

[Handoff packet](handoff_parameters.json) gives the exact fitted coordinates,
sampled ranges, evidence ledgers, Engine identity, and SHA-256 hashes.
[Column inputs](column-inputs) contains per-set `parameters.json`,
`engine-reactions.json` and `ideal-gas-thermochemistry.json`. Use all three
from the same set. Within the column configuration, point the reactive input
paths and corresponding hashes at that set's three files and use the
verified Engine wheel. Keep the nine
liquid species and the three neutral vapor species in the Engine component
order. The column reaction and caloric loaders reproduced each qualified
bubble pressure exactly at 373.15 K, 30 wt% and loading 0.25. The packet verifier
checks the files and repeats this state through the locked Engine.

Run from the repository root. The `timeout` command supplies an elapsed limit
because the installed `agent-heavy` forwards the command under the agent
slice. The pilot sampled six or seven requests per protocol with three
workers, ranging from 1.3 s for the grid to 5.0 s for the census. The grid's
dominant cost is the coupled equilibrium and optimized search at each state.
The absolute-pressure protocols also evaluate the supplied bank. Grid requests
are grouped by temperature for prepared-trial reuse without changing the
search.

```bash
study=analyses.amines.results.prototype.mea-stripper-gates
OMP_NUM_THREADS=1 agent-heavy -- timeout 180 uv run --locked python -m "$study.qualify" PAS-prime full --pilot
OMP_NUM_THREADS=1 agent-heavy -- timeout 900 uv run --locked python -m "$study.qualify" PAS-prime full
OMP_NUM_THREADS=1 agent-heavy -- timeout 900 uv run --locked python -m "$study.qualify" PAS full
for label in PAS-prime PAS; do
  OMP_NUM_THREADS=1 agent-heavy -- timeout 150 uv run --locked python -m "$study.qualify" "$label" measured-completion
done
OMP_NUM_THREADS=1 agent-heavy -- timeout 120 uv run --locked python -m "$study.qualify" P0 extension
OMP_NUM_THREADS=1 agent-heavy -- timeout 180 uv run --locked python -m "$study.evaluate" replay
OMP_NUM_THREADS=1 agent-heavy -- timeout 240 uv run --locked python -m "$study.evaluate" process
OMP_NUM_THREADS=1 agent-heavy -- timeout 300 uv run --locked python -m "$study.evaluate" transfer
uv run --locked python -m "$study.handoff"
uv run --locked python -m "$study.handoff" --verify
AMINE_PUBLICATIONS_ROOT="/path/to/Publications/papers/amine-thermodynamics" uv run --locked python -m analyses.amines.displays --check
```

The display check exited 0 with 27 tables and 17 figures from 154 records. The repository and MEA eNRTL suites each passed 106 tests. Ruff passed on the study scripts and the project.
