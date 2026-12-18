# How much does the temperature law matter?

Issue 485 tests empirical corrections to the unlike dispersion energy,
`(1 − kᵢⱼ) √(εᵢ εⱼ)`. The linear and reciprocal forms reflect the separate
calibrations of the inherited parameters. Neither form identifies a unique
molecular interaction. All new calculations use ePC-SAFT 0.2.2, merged
a8a8c44f, SHA-256
`9be64841c8587d7e7625a1941670afa978057e04bf1eea4c2ba33aad32afea08`.
Input paths and hashes accompany the numeric results.

## Water–anion cascade

[Salt rows and fits](salts.json.gz) use Peiper–Pitzer Table 6 model values at
0.1 MPa and 278.15–318.15 K through 1 mol/kg. The sodium law stays at
−1 − 0.007981(T − 298.15). Held species and pairs, charge closure and ideal
neutral CO₂ subtraction follow the retained sodium-salt fit. The first
45 rows fit bicarbonate with carbonate held at −0.25. The next 45 fit
carbonate with bicarbonate fixed. Each fit starts at the local tangent of
the corresponding linear fit. Both use a φ scale of 0.01. Six of the
45 mixed rows require negative hydroxide for charge closure and remain
listed outside the 39-row scores.

| Group | Linear AARD % | Reciprocal AARD % | Linear max % | Reciprocal max % |
|---|---:|---:|---:|---:|
| NaHCO₃ | 0.163 | 0.167 | 0.470 | 0.481 |
| Na₂CO₃ | 5.111 | 5.085 | 8.280 | 8.307 |
| Mixed | 2.561 | 2.569 | 6.302 | 7.061 |

For k = a + B(1/T − 1/298.15), the two (a, B/K) pairs are
(0.11413428, −339.61760) and (−1, −354.15607). Carbonate remains at its
intercept bound. Linear stage costs of 0.606704 and 411.791823 become
0.649159 and 410.805196. Independent prediction replay differs from the
reciprocal optimizer by at most 1.8 × 10⁻¹¹ in φ. Exact rational rebasing
and single rounding give the same k and k′ at both references, with
313.15 K intercepts 0.16869677 and −0.94310178.

The largest bicarbonate shift in φ is 0.00027, below one printed increment
of 0.001. The carbonate shift reaches 0.00441, but its mean residual by
temperature remains negative (−0.042 to −0.033). Bicarbonate retains
larger positive residuals at the temperature extremes. The mixed shift
reaches 0.00507. These changes affect the calibration region as well
as extrapolation. At 393.2 K the bicarbonate and carbonate values change
from 0.48538 and −0.81340 to 0.38949 and −0.71286.

## AMP phase comparison

The two [reported](amp-linear-reported.json.gz) and
[ablated](amp-linear-without-hot-pressures.json.gz) linear-law searches
were repeated with the [reported](amp-reciprocal-reported.json.gz) and
[ablated](amp-reciprocal-without-hot-pressures.json.gz) endpoints after
changing only the two water–anion nodes. Each cell has 666 requests under
each protocol and 630 distinct conditions after matching 36 aliases.
The bank contains 7,301 supplied trials, with absent-species exclusions.
Each new screen rebuilds the parents, including the pressure calculated
from its own bubble. Completion repeats the native trials. The linear
ablated cell repeats the entire applicable supplied bank in completion.
The other cells use the #441 pilot procedure, checking the first and last
minima per applicable count against each cell's own exhaustive screen.

| AMP endpoint | Water–anion law | Minimum native TPD/RT | Minimum supplied TPD/RT | Confirmed liquid pairs | No resolved descent |
|---|---|---:|---:|---:|---:|
| Reported | Linear | −1.42 × 10⁻¹³ | +0.000326 | 0 | 630 |
| Reported | Reciprocal | −1.14 × 10⁻¹³ | +0.000392 | 0 | 630 |
| Without hot pressures | Linear | −0.010569 | −0.009560 | 106 | 524 |
| Without hot pressures | Reciprocal | −0.002285 | −0.002148 | 46 | 584 |

The [matched comparison](cross.json.gz) loses 60 splits on switching to
reciprocal laws, gains none and retains 46 in the ablated fit. Both sets
span 26.8–30.0 wt% AMP. The split range contracts from 363.15–393.2 K
and α = 0.298–0.966 to 373.15–393.2 K and α = 0.429–0.966.
The grid count changes from 90 to 44 and the observation-based count
from 16 to 2. This reduces the extent of predicted demixing and preserves
the distinction between reported and ablated endpoints.

The linear ablated keys match the historical 83 direct plus 23 recovered
under #441. On 0.2.2 the supplied protocol gives 86 direct plus 20
recovered, versus 37 plus 9 with reciprocal laws. A negative raw minimum
alone does not establish splitting. Accepted pairs have positive amounts,
distinct liquid roots, scaled pressure, charge, element and equilibrium
closure, and a Gibbs decrease larger than the numerical error by a factor
of at least 66. The largest accepted equilibrium residual is 4.0 × 10⁻¹³.
The records preserve rejected starts, including coalescence and vanishing
phases. A failed start does not overturn a closed lower-Gibbs pair at the
same state. Negative searches are finite and cannot prove global stability.

At the 16 measured pressures implicated by either ablated screen, the
linear ablation gives 16 liquid pairs. The reciprocal ablation retains
only Tong rows 31 and 44. At all 18 pairs, two liquids give the lowest
Gibbs energy found and the incipient-vapor pressure lies below the
measured pressure. With the reported fit, the linear and reciprocal laws
give 5 and 8 liquid–vapor pairs, respectively, with no resolved additional
liquid at any of the 13 pairs. The other reported controls show no
resolved descent. Cross-seeding the original search pressures with pairs
from the other cells gives no additional descent in 272 checks.

## Caloric effects at matched liquid states

[Caloric results](calorics.json.gz) list the 11 distinct nonzero water
laws at their native references and the separate 333 K CESAR1 C4-heat
slope. No blend or PZ states enter the caloric comparison. Linear k′ = b
and k″ = 0. Reciprocal k′ = −B/T² and k″ = 2B/T³. With dimensionless
residual Helmholtz energy f at fixed density and composition,

- Dₜ f = fₜ + fₖ · k′
- Dₜ² f = fₜₜ + 2 fₜₖ · k′ + k′ᵀ fₖₖ k′ + fₖ · k″
- hʳ = RT(Z − 1) − RT² Dₜ f
- cₚʳ = −R(2T Dₜ f + T² Dₜ² f) + T(Dₜ P)²/(ρ² Pᵨ) − R

Thus even linear laws change heat capacity. Full minus tangent isolates
curvature. Tangent minus frozen measures the slope effects. Each toggle
changes either one pair or all pairs, holding k fixed at the state. The
all-pair effect minus the sum of single-pair effects retains interactions,
reaching +4.248 J/(mol feed K) for equilibrium cₚ in MDEA at 403.15 K.

The table gives full minus frozen at 313.15 K. Residual terms use a mole
of true species. Solution cₚ uses a mole of analytical feed. The absorption
interval adds pure CO₂ vapor from α = 0.20 to 0.25 at fixed T and P,
with negative enthalpy for exothermic absorption. The matched liquid and
equilibrium cₚ are evaluated at α = 0.25. The pressure is the larger of
100 kPa and 1.05 times the upper endpoint bubble pressure, following the
duty liquid convention. Stocks are 30 wt% except 50 wt% MDEA.

| Model | Δhʳ J/mol | Δcₚʳ J/(mol K) | ΔHabs kJ/mol CO₂ | Δcₚ,eq J/(mol K) |
|---|---:|---:|---:|---:|
| MEA P0 | 449 | −3.47 | −16.13 | 4.69 |
| DEA Fit A | −580 | 3.56 | −14.98 | 11.74 |
| MDEA Fit A | −3163 | 5.42 | −13.13 | 5.69 |
| AMP Fit A | −1550 | 9.97 | −6.03 | 13.82 |
| MEA PAS′-SO | 660 | −5.02 | −18.90 | 4.93 |

Curvature accounts for +7.92 J/(mol species K) of the AMP residual
heat capacity change and +10.46 J/(mol feed K) of its equilibrium change
at 313.15 K. Across the matched states, replacing the full laws by their
tangents changes hʳ by at most 1.5 × 10⁻¹¹ J/mol species and absorption
enthalpy by at most 5.3 × 10⁻⁸ J/mol CO₂. Both enthalpies depend on the
first derivative of k at the state.

Each model also has 353.15, 373.15 and 393.15 K results. Only the four
reported models have a 403.15 K extension under the #464 declaration.
The original reaction extrapolations are flagged separately. The system
enthalpy includes the aqueous infinite-dilution references, reactions
and ideal terms. At 403.15 K in AMP the liquid residual contribution to
the absorption difference is −13.778 kJ/mol CO₂. The remaining terms
contribute +13.364, leaving −0.414. The pure-gas and neutral ideal
anchors are common to the two toggles.

All 312 evaluations reproduce pressure and log fugacity coefficients
at fixed T, ρ and x. With centered steps of 0.020, 0.010 and 0.005 K,
maximum absolute hʳ errors fall from 0.000361 to 0.0000232 J/mol.
The cₚʳ errors from differencing hʳ at fixed P and x stay below
1.6 × 10⁻⁷ J/(mol K) on the liquid branch. The largest relative density
offset is 1.9 × 10⁻⁵. Differencing complete solution enthalpies at
±0.010 K reproduces equilibrium cₚ within 5.8 × 10⁻⁷ J/(mol feed K).

## MDEA–water conditional sensitivity

[Objective and predictions](mdea.json.gz) hold the other six coordinates
fixed, including the reported weights for Kim and Kuranov binary pressures.
The reciprocal tangent at 423 K has B = −169.5103 K. The two-coordinate
refit gives a = −0.12447468 and B = −67.8408 K. The same 277 fitted rows
enter each cost. The 11 Kuranov 413 K pressures are held out.

| Law | Cost | Kim AARD % | Kuranov binary % | Kuranov 413 K % | Carson heats % | cₚ % |
|---|---:|---:|---:|---:|---:|---:|
| Reported | 17.465 | 1.36 | 1.71 | 4.74 | 13.11 | 2.54 |
| Reciprocal tangent | 474.716 | 3.07 | 1.65 | 4.83 | 13.33 | 48.23 |
| Conditional refit | 80.550 | 0.58 | 0.37 | 17.98 | 17.95 | 16.80 |

The refit improves binary calibration while losing caloric and hot-pressure
accuracy. At 1.466 MPa all three laws stay below the [sampled binary gap
threshold](mdea-gap.json.gz) at 33 temperatures from 290 to 423 K.
The minimum margins to the no-gap side are 0.02008, 0.02008 and 0.05215.
The refined hull has no gap at either 422.04 or 430 K for any of the
three laws, so those probes give no onset bracket. This is a sensitivity
check with a finite composition grid.

## Why the MEA bounds matter

[Mechanism evidence](mechanism.json.gz) traces the selected parameters
and scores to the retained #450 and salting-out studies. P0 suppresses
MEAH⁺–bicarbonate dispersion with k = +1 and doubles the geometric mean
for MEAH⁺–carbamate with k = −1. Widening PAS′ lowers its own 417-row
cost by 8.74% while both ion pairs hit −2 and carbamate σ reaches 5.8 Å.
Absorber AARD rises from 17.38% to 23.31% over the same 23 observations.

PAS′-SO (S2 start B) brings bicarbonate to −0.083886 and leaves carbamate
at −1. Relative to P0, Wong Henry AARD falls from 69.8% to 6.4% and the
N₂O analogy from 29.8% to 7.4%, both calibration comparisons. Wong
molecular CO₂ AARD rises from 35.9% to 44.0%. At 303.15, 313.15 and
323.15 K the fitted Wong pressure-path secants are +47, +470 and +1422
Pa m³/mol per unit loading, versus −155, −235 and −340 at fixed 1 MPa
over α = 0.15–1.05. The loading endpoints differ. At α = 0.496 the
313.15 and 333.15 K Dugas pressure deficits are 55.8% and 41.1%.
The trade-offs support compensation and weak physical identification.
They do not isolate Born, Debye–Hückel, solvation or association effects.

## Reproduction

From the repository root, run
`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 AGENT_HEAVY_CORES=2 agent-heavy uv run --locked python -m analyses.amines.flagship_temperature all`.
The individual stages are `salts`, `screen`, `cross`, `calorics`, `mdea`
and `mechanism`. Phase working files remain under
`.pse-runs/flagship-temperature/`. Run the screen before the cross.
