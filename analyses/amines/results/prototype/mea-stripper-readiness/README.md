# MEA stripper readiness

This fixed-parameter assessment compares the reported Fit A (P0), the #114
provisional vector (PAS), and the selected loading-error-weighted prototype
(PAS′). It informs the choice of thermodynamics for a process development
model spanning the absorber, stripper, and cross-exchanger. The original-fit
and added-cohort results measure agreement on data used for calibration or
prototype selection. The other-cohort results measure agreement on retained
comparisons. The source campaigns vary in apparatus, composition, and the use
of a solvent-vapor correction. [Issue #450](https://github.com/tannerpolley/Amine-Thermodynamics/issues/450)
· [Column issue #114](https://github.com/tannerpolley/MEA-Absorption-Column/issues/114)
· [Source and loading reconciliation](../../../../../docs/scientific/research/mea-vle-reconciliation.md)

## Results and decision

**Keep Fit A as the reported baseline and carry PAS′ as the process
candidate.** Both broader fits improve pooled CO₂ pressure agreement by
about 3.5 percentage points and reduce the large negative stripper bias.
They increase the errors on the original fitted sources, lean loadings,
and the 333 K band. The 0.083 percentage-point difference in pooled AARD
between PAS and PAS′ is small compared with those changes. PAS′ has the
lower error on the held-out rows and on Dugas, while PAS has the smaller
pooled signed bias. The evidence supports a process-specific preference
for PAS′ and leaves promotion subject to the downstream and stability
assessment.

At 393 K, the broader fits cut AARD from 34.74% to about 20.5%.
Across nominal 373–393 K and $0.15\le\alpha\le0.45$, AARD is
32.75%, 18.02%, and 18.16% for P0, PAS, and PAS′. Across nominal
313–333 K and $0.20\le\alpha\le0.50$, it is 28.99%, 28.60%, and
28.63%. The large improvement on the 23 added rich-absorber points
therefore coexists with little change across the wider absorber operating
range. Over all 12 Dugas points, AARD is 30.31%, 23.23%, and 22.41%.
At $\alpha=0.496$, PAS′ returns 2.218 and 10.907 kPa at 313.15 and
333.15 K, against 4.216 and 16.157 kPa. Its pressure deficits are still
47.4% and 32.5% at those states. [Pressure rows](pressure-rows.csv)

The pressure tables give AARD / signed bias in percent. The full CSV also
gives median absolute relative error, each remaining temperature, source
breakdowns, and source-by-role results.

| Temperature (K) | Scored / inventory | P0 | PAS | PAS′ |
| --- | ---: | ---: | ---: | ---: |
| All VLE | 369 / 441 | 34.68 / -18.16 | 31.11 / +1.92 | 31.19 / +4.05 |
| ≤313.15 | 124 / 140 | 33.67 / -18.84 | 32.37 / -4.09 | 32.71 / -0.26 |
| 333.15 | 72 / 72 | 33.66 / -4.78 | 36.60 / +15.03 | 37.09 / +17.01 |
| 353.15 | 56 / 56 | 38.89 / -8.42 | 36.07 / +15.42 | 35.54 / +16.59 |
| 373.15 | 25 / 25 | 34.26 / -30.02 | 29.67 / -4.79 | 29.72 / -3.27 |
| 393.15 | 64 / 67 | 34.74 / -31.12 | 20.43 / -4.24 | 20.51 / -4.27 |
| Other temperatures | 28 / 81 | 33.62 / -28.74 | 27.22 / -12.07 | 26.36 / -9.76 |

| Loading or calibration role | Scored / inventory | P0 | PAS | PAS′ |
| --- | ---: | ---: | ---: | ---: |
| Lean, α < 0.25 | 98 / 104 | 33.88 / +9.49 | 37.62 / +24.86 | 37.82 / +25.14 |
| Mid, 0.25 ≤ α < 0.35 | 51 / 62 | 26.42 / -12.76 | 22.09 / +9.71 | 22.19 / +9.49 |
| Rich, 0.35 ≤ α ≤ 0.50 | 127 / 165 | 31.58 / -25.34 | 24.97 / +1.29 | 25.13 / +2.74 |
| Over-rich, α > 0.50 | 93 / 110 | 44.30 / -40.44 | 37.57 / -25.65 | 37.42 / -19.38 |
| Original fitted | 47 / 47 | 11.34 / +0.94 | 25.58 / +23.13 | 29.05 / +27.64 |
| Added absorber | 23 / 23 | 34.71 / -34.08 | 18.81 / -13.65 | 17.38 / -12.11 |
| Added stripper | 87 / 87 | 35.01 / -31.13 | 23.20 / -4.85 | 23.28 / -4.42 |
| Held out | 212 / 284 | 39.72 / -15.34 | 36.92 / +1.69 | 36.41 / +4.05 |
| Prior evaluated union | 289 / 295 | 31.61 / -14.04 | 28.24 / +7.24 | 28.77 / +8.97 |

The pooled median absolute relative error is 29.47%, 21.97%, and 22.68%.
With GC-first Jou loading the pooled AARD / bias becomes 34.7971% /
−18.3694%, 31.0259% / +1.6382%, and 31.0704% / +3.7480%, in the
same order. Across the ten Jou rows whose loading changes, GC-first
AARD is 27.25%, 22.46%, and 20.66%. The overall conclusion survives
the loading convention. [Jou sensitivity](jou-sensitivity.csv)

The property table gives AARD in percent. The refits improve the pooled
absorption enthalpy and loaded total pressure. Both speciation cohorts
show higher errors and heat-capacity and density errors shift slightly.
The 61 Böttinger and Jakobsen NMR targets and 76 Matin targets derived
from titration have separate scores. The 94 common149 speciation targets
span both methods.

The three vectors share 129 scored heat targets. At 393.15 K the five
Vinjarapu Table 5 targets and seven Kim 2014 targets belong to separate
source cohorts. All eight additional Vinjarapu Table 4 targets use
integral heats from unloaded solvent at 313.15 K and 17.34 bar. Rows
09–13 admit the liquid-only calculation for all three vectors. Row 14
admits it for P0, and the two prototypes predict bubble pressures of
28.59 and 29.87 bar. At rows 15–16, each vector predicts a bubble
pressure above the experimental pressure. At row 09, the three models
give 77.86, 80.85, and 80.52 kJ/mol CO₂ against 79 kJ/mol. The row ledger
preserves each comparison and the bubble pressures that prevent matching the measured
flow-mixing heat on the liquid-only basis. [Property rows](property-rows.csv)

| Property | Scored / inventory | P0 | PAS | PAS′ |
| --- | ---: | ---: | ---: | ---: |
| NMR speciation | 61 / 61 | 6.428 | 6.762 | 6.926 |
| Matin titration-derived speciation | 76 / 76 | 24.638 | 28.711 | 29.122 |
| Absorption enthalpy | 129 / 148 | 14.728 | 13.282 | 13.298 |
| Vinjarapu Table 4 heat at 313.15 K | 13 / 16 | 2.128 | 3.160 | 2.742 |
| Vinjarapu Table 5 heat at 393.15 K | 5 / 5 | 5.754 | 2.881 | 3.049 |
| Kim 2014 heat at 393.15 K | 7 / 7 | 9.956 | 8.971 | 9.176 |
| Liquid heat capacity | 60 / 77 | 2.777 | 2.814 | 2.811 |
| Liquid density | 234 / 234 | 0.281 | 0.288 | 0.288 |
| Loaded total pressure | 133 / 308 | 17.938 | 13.802 | 13.300 |
| Water partial pressure | 55 / 55 | 2.874 | 2.760 | 2.769 |
| MEA partial pressure | 55 / 55 | 31.980 | 31.829 | 32.052 |
| Kiepe CO₂–water total pressure | 39 / 39 | 2.667 | 2.667 | 2.667 |
| Cai boiling temperature | 25 / 25 | 0.369 | 0.372 | 0.372 |
| Cai vapor water mole fraction | 25 / 25 | 2.607 | 2.621 | 2.619 |
| Jakobsen carbonate carbon share | 10 / 10 | 89.863 | 99.306 | 99.381 |

## Numerical accounting

Each vector has 1,726 observation targets. The admitted calculations
converged at their requested tolerance, with 1,272 available for P0 and
1,271 each for PAS and PAS′. The remaining targets have explicit source
or domain dispositions.

| Observation family | Inventory per vector | Converged | Refusals per vector |
| --- | ---: | ---: | --- |
| Loaded MEA CO₂ partial pressure | 441 | 369 | 72 outside 293.15–393.15 K, including 16 colder and 56 hotter |
| Other pressure targets | 590 | 243 | 51 outside the temperature interval and 296 with source exclusions |
| Other properties | 695 | 660 P0, 659 PAS and PAS′ | 17 outside the heat-capacity loading domain, 16 above the calorimetry loading ceiling, and 2 P0 or 3 PAS and PAS′ with calculated bubble pressures above the experimental pressure |

All 500 isotherm grid states per vector converged. The GC sensitivity
has 124 Jou rows per vector, with ten recalculated loading coordinates.
A separate check matched 209 pressure rows per vector to the retained
#450 calculations at the same coordinates. Their maximum relative
pressure discrepancy was 3.75 × 10⁻¹³. All nine bubble checks agreed
to the reported precision across both starts. The display check exited 0
against the Publications checkout (27 tables, 17 figures). All three
240 dpi PNGs were inspected, and their PDF counterparts have vector
plots and text. [Numerical provenance](summary.json)

## Population and scoring

- The pressure pool covers the complete retained canonical MEA partial-pressure
  inventory and the separately retained Jou, Wagner, Tong, and Dugas
  transcriptions. It includes domain-review and composition-transfer candidates
  and records their lifecycle dispositions. Source row identity resolves overlaps
  among the fitted, expanded, off-window, Wagner, and #450 datasets. Jou
  extensions are checked against the canonical temperature and pressure pairs
  and checked against the canonical loading before merging any matching entries.
  The six #450 Dugas points belong to the same 12-row Table 1 series here.
- Each calculation uses the measured temperature, unloaded MEA mass fraction or
  published MEA molality, and mol CO₂ per mol analytical MEA. The primary
  comparison uses the canonical loading column for Jou, including the arithmetic
  mean present on some fitted rows. Additional Jou transcriptions use the #450
  GC-first convention and fall back to BaCO₃ when GC is absent. The alternate
  comparison applies GC where #450 or the source transcription records it and
  retains the primary coordinate otherwise. Both are evaluated against the same
  pressure observations. [Prior Jou reconciliation](../mea-loading-error/README.md)
- The ≤313.15 K band includes every recorded temperature at or below the
  threshold. The four warmer nominal bands admit actual temperatures within 2 K.
  Exact remaining temperatures have their own rows in the CSV. The isotherm
  figure uses ±2 K for all five nominal panels and ±1.5 percentage points for 30
  wt% MEA. The three model curves use exactly 30 wt% at the listed temperature.
- The pressure pool uses positive source CO₂ partial pressures. Wagner Table 4
  and Aronu Table 4 enter as measured total pressure. All 27 Kim calorimeter
  pressures appear in the auxiliary ledger with source exclusions. Ten give
  negative subtractions and 17 use the constant solvent-pressure assumption.
  The cross-property ledger includes loaded total pressure, Hilliard
  solvent partial pressures, CO₂-free Cai MEA–water boiling temperatures and
  vapor water mole fractions, and amine-free Kiepe CO₂–water total pressure.
  The Jou cell total pressures and estimated solvent terms and Tong's reported
  solvent correction have explicit source dispositions. Tong total pressure is
  reconstructed as the sum of the published partial pressure and solvent term.
  [Pressure inventory and dispositions](../mea-rich-stripper/inventory.csv)
- Speciation keeps the retained measured species and aggregates on their
  declared amount basis. The common149 speciation subset has 94 targets.
  The canonical inventory records the disposition of all 639 source rows.
  Its 139 evaluated source rows map to 137 targets because two Jakobsen
  targets each combine bicarbonate and carbonate observations. The other
  500 source rows carry explicit exclusions. Derived Jakobsen carbonate
  carbon shares are reported separately. Heat is
  expressed as positive exothermic heat per mole of added CO₂, with the retained
  loading intervals and pressure checks. The four fitted heat capacities are
  converted from J per mol feed per K to kJ per kg per K. The broad density
  and heat-capacity comparisons keep the source observations and declared
  composition and loading restrictions. Five unloaded Amundsen observations
  occur in both the fitted and broad density tables under different IDs.
  Each retains its fitted identity and counts once.
- AARD is the unweighted mean of the absolute values of
  $100(p_\mathrm{calc}/p_\mathrm{obs}-1)$. Bias is the signed mean on the
  same rows. Each three-vector comparison uses their common accepted rows.
  The summaries give the total observation count, each vector's convergence
  count, the matched count, the relative-error count after zero denominators,
  and the full status counts. This convention gives each observed row equal
  weight and gives larger campaigns more influence on pooled AARD. Native-unit
  MAE is also tabulated, particularly for near-zero species fractions.

## Files and replay

| File | Contents |
| --- | --- |
| [Pressure observations](pressure-rows.csv) | Coordinates, source locators, dispositions, predictions and Engine messages for each vector |
| [Pressure summary](pressure-summary.csv) | Pooled and stratified pressure statistics with denominators and refusals |
| [Jou sensitivity](jou-sensitivity.csv) | Canonical and GC-first scores for Jou and the resulting pooled pressure comparison |
| [Property observations](property-rows.csv) | Non-VLE predictions, property units, conditions and dispositions |
| [Property summary](property-summary.csv) | Property, source, temperature and fit-subset statistics, including separate pressure quantities |
| [Canonical speciation dispositions](speciation-disposition.csv) | All source rows, with a comparison identity or an exclusion reason |
| [Isotherm values](isotherm-rows.csv) | Curve values and solver outcomes at each retained grid point |
| [Numerical provenance](summary.json) | Engine commit and wheel digest, input hashes, vector changes and bubble-start checks |
| Isotherms | [PNG](figures/fig1_isotherms_absorber_stripper.png) · [PDF](figures/fig1_isotherms_absorber_stripper.pdf) |
| Errors by temperature, loading and property | [PNG](figures/fig2_tradeoff_by_temperature_and_property.png) · [PDF](figures/fig2_tradeoff_by_temperature_and_property.pdf) |
| Pressure residuals by loading | [PNG](figures/fig3_residuals_vs_loading.png) · [PDF](figures/fig3_residuals_vs_loading.pdf) |

From the repository root, evaluate and then render from the retained CSVs.

```sh
study=analyses/amines/results/prototype/mea-stripper-readiness
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=. uv run --locked python "$study/evaluate.py"
uv run --locked python "$study/plot.py"
```

The evaluation uses the fixed reference pressure and native Engine
equilibrium and property predictions through the reported MEA route.
Equilibrium solves dominate the work. Observations shared by analysis
inventories and unchanged Jou loading coordinates reuse the same calculations.
The file hashes and selected parameter coordinates are in the numerical
provenance record.

The prototype CSVs retain 11 fitted coordinates. The Engine chart completes
the packing, Born, and Debye–Hückel diameters for MEAH⁺ and MEACOO⁻ from
their segment diameters. A diagnostic that replaced only the 11 magnitudes
returned 55.007 Pa at an added Aronu state for PAS, compared with the retained
84.362 Pa. Engine wheels `c8867574` and `38fba6d4` agreed at 55.007 Pa
under the incomplete construction. Completing the chart restored 84.362 Pa
on `38fba6d4`, with all six comparisons across the two diagnostic states
and three vectors within 6.1 × 10⁻¹² Pa of the retained values. The evaluator
checks those states before running the full inventory.
