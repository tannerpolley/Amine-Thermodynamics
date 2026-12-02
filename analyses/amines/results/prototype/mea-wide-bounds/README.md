# Wider interaction bounds in the MEA loading-error refit

Widening the three PAS′ bounds lowers the same weighted objective by 8.7%.
The pressure trade-off remains. Original Hilliard AARD drops from 23.0%
to 20.4%, original Jou stays at 36.8%, and stripper AARD drops from 23.2%
to 19.9%. Absorber AARD rises from 17.4% to 23.3%. At α = 0.496, the
Dugas predictions drop to 1.74 and 8.62 kPa at 313.15 and 333.15 K,
59% and 47% below the measured pressures. The widened fit takes both
ion-pair coefficients to −2 and reaches the existing carbamate diameter
limit. With these three widened bounds and the same 417 observations
and weights, the pressure trade-off persists alongside larger unlike-pair
dispersion and larger changes to the transfer parameters.

## Fit definition

PAS′w uses the [PAS′ observations, GC-first Jou rule, and fixed loading-error scales](../mea-loading-error/README.md#loading-error-refits).
The 417 fitted rows matched the archived PAS′ declaration, including
their state definitions, weights, and residuals. The only changes to the
parameter bounds are MEAH⁺–water kᵢⱼ at 313.15 K to [−1.0, 0.5],
MEACOO⁻–MEAH⁺ kᵢⱼ to [−2, 1] as in [#446 M2](https://github.com/tannerpolley/Amine-Thermodynamics/issues/446),
and HCO₃⁻–MEAH⁺ kᵢⱼ to [−2, 2]. Start E uses the reported endpoint.
The other start uses the selected archived PAS′ endpoint on the same
optimizer chart. The earlier [fit and replay functions](../../../fit.py)
ran with the PAS′ controls on cores 0–2 in the user units
`amines-450c-pas-prime` and `amines-450c-e`.

The Engine wheel comes from [Engine main commit c8867574](https://github.com/tannerpolley/epcsaft/commit/c8867574c4d1dc4f9f35ff9f2186a13c3208c1d3).
Its SHA-256 is `48309bb7e9ccbab1f436c4e294a873e745c368bbe57e8cf14f113ad75cbb574c`.

## Pressure results

Each objective uses its arm's fitting rows and weights. PAS′ and PAS′w
use the same objective. P0 has 307 rows, and PAS″ uses a loading-uncertainty
floor on specified source windows.

| Arm | Start | Rows | Objective |
| --- | --- | --- | --- |
| P0 | E | 307 | 152.9324 |
| PAS′ | E | 417 | 237.6898 |
| PAS″ | E | 417 | 221.3052 |
| PAS′w | PAS′ endpoint | 417 | 216.9213 |

All pressure scores use the same GC-first scoring coordinates at nominal
30 wt% MEA, with Kiepe's amine-free CO₂–water binary total pressures as
the exception. The absorber window covers 313–333 K and α = 0.35–0.50.
The stripper window covers 373.15–393.15 K. Each cell gives AARD / signed
bias in percent. Signed bias averages 100 × (calculated − observed) / observed.
The other comparisons use CO₂ partial pressure.

| Group | Source | N | P0 | PAS′ | PAS″ | PAS′w |
| --- | --- | --- | --- | --- | --- | --- |
| Absorber | All rows | 23 | 34.7 / -34.1 | 17.4 / -12.1 | 16.6 / -8.8 | 23.3 / -12.5 |
| Absorber | Aronu | 15 | 37.0 / -37.0 | 16.9 / -14.6 | 15.8 / -11.3 | 22.6 / -16.4 |
| Absorber | Idris | 6 | 21.6 / -19.2 | 12.2 / +2.2 | 12.7 / +6.1 | 17.3 / +8.5 |
| Absorber | Wagner | 2 | 56.6 / -56.6 | 36.7 / -36.7 | 33.9 / -33.9 | 46.3 / -46.3 |
| Stripper | All rows | 87 | 35.2 / -31.3 | 23.2 / -4.6 | 23.5 / -0.8 | 19.9 / -5.2 |
| Stripper | Jou | 29 | 35.9 / -26.6 | 37.8 / -0.9 | 40.8 / +3.4 | 27.4 / +1.4 |
| Stripper | Ma’mun | 19 | 38.7 / -38.7 | 14.1 / -14.1 | 10.5 / -10.3 | 13.2 / -13.2 |
| Stripper | Tong | 12 | 37.9 / -37.9 | 13.7 / -11.3 | 12.1 / -8.4 | 15.0 / -14.6 |
| Stripper | Wagner | 12 | 28.4 / -28.4 | 11.2 / -0.6 | 12.2 / +4.5 | 12.6 / +0.2 |
| Stripper | Xu | 15 | 32.5 / -28.0 | 23.6 / +2.1 | 24.5 / +5.0 | 23.7 / -4.5 |
| Original fitted | Hilliard | 30 | 8.3 / -3.7 | 23.0 / +21.0 | 27.1 / +27.0 | 20.4 / +18.9 |
| Original fitted | Jou | 17 | 17.8 / +5.9 | 36.8 / +34.6 | 42.7 / +41.1 | 36.8 / +34.0 |
| Original fitted | Kiepe | 39 | 2.7 / +0.3 | 2.7 / +0.3 | 2.7 / +0.3 | 2.7 / +0.3 |
| Dugas | All states | 6 | 42.1 / -42.1 | 24.4 / -22.2 | 22.7 / -19.1 | 29.6 / -23.7 |

Relative to P0 on those same coordinates, the original Hilliard and Jou
AARD ratios are 2.46 and 2.07. Relative to the original-row loading-error
fit P0′, they are 2.39 and 2.04. Both exceed the [#450 factor-of-two target](https://github.com/tannerpolley/Amine-Thermodynamics/issues/450).
The net stripper improvement is driven by its 29 Jou rows, whose AARD
falls from 37.8% to 27.4%. [Exact pressure values](pressure.csv) ·
[Group and source scores](pressure-summary.csv) · [Reference arms](../mea-loading-error/pressure-summary.csv)

![Pressure AARD by group and signed Dugas deviations at six states](pressure-comparison.png)

## Parameter movement

Values marked lower or upper reached their respective bounds. Changes
in standard-error units use the reported P0 conditional standard errors.
A dash marks a reported coordinate on a bound without a conditional
standard error.

| Parameter | P0 | PAS′ | PAS″ | PAS′w | PAS′w change / reported SE |
| --- | --- | --- | --- | --- | --- |
| MEACOO⁻–water kᵢⱼ | -0.166058 | -0.0259081 | -0.051512 | 0.192248 | +3.60 |
| MEAH⁺–water kᵢⱼ at 313.15 K | -0.245955 | -0.5 (lower) | -0.5 (lower) | -0.846353 | -5.59 |
| MEACOO⁻–MEAH⁺ kᵢⱼ | -1 (lower) | -1 (lower) | -1 (lower) | -2 (lower) | — |
| MEAH⁺–water reciprocal-T slope (K) | 108.624 | 195.286 | 205.607 | 176.667 | +2.09 |
| MEAH⁺ σ (Å) | 5.01087 | 4.54076 | 4.40665 | 4.37523 | -1.04 |
| **MEACOO⁻ σ (Å)** | 5.2002 | 5.54974 | 5.63747 | 5.8 (upper) | +0.99 |
| MEA–water kᵢⱼ | -0.0883119 | -0.0881459 | -0.088077 | -0.0888733 | -0.34 |
| MEA–water reciprocal-T slope (K) | -5.38292 | -4.45842 | -4.41631 | -5.62947 | -0.10 |
| MEAH⁺ ε/kB (K) | 179.573 | 159.874 | 164.714 | 153.462 | -0.78 |
| **MEACOO⁻ ε/kB (K)** | 203.871 | 216.394 | 205.534 | 454.753 | +6.36 |
| HCO₃⁻–MEAH⁺ kᵢⱼ | 1 (upper) | -1 (lower) | -1 (lower) | -2 (lower) | — |

The MEAH⁺–water coefficient is interior at 313.15 K and varies from −0.846
at 313.15 K to −0.961 at 393.15 K. Both ion-pair coefficients reach their
new lower bound. The carbamate diameter reaches its existing 5.8 Å upper
bound. At both starts the objective gradient points toward lower values
for the two ion-pair coefficients and a larger carbamate diameter.
At kᵢⱼ = −2, the unlike-pair rule gives a dispersion energy of three times
the geometric mean, versus twice at kᵢⱼ = −1. These are large adjustments
in a formulation that also includes explicit electrostatics.
[Dispersion combining rule and temperature dependence](../../../../../docs/scientific/latex/sections/epc_saft_equation_of_state.tex#L26)

Both DEA and AMP take the MEA carbamate diameter and dispersion energy as
donors. The diameter moves from 5.550 to 5.800 Å and the energy from
216.39 to 454.75 K, a rise of 238.36 K. Those endpoints are +0.99 and
+6.36 P0 conditional standard errors. DEA scales the diameter and AMP
uses it as a lower bound. Both fix the energy to the MEA value. AMP's
fixed carbamate–water donor changes from −0.02591 to +0.19225 and DEA's
cation–bicarbonate donor changes from −1 to −2. These are changes in the
candidate MEA donor values. [Transfer declarations](../../../fit.py) ·
[Both starts' endpoints, bounds, and gradients](parameters.csv)

## Dugas zero-flux pressure

The six observations are for 7 mol MEA per kg water. Loading α is mol CO₂
per mol MEA. Dugas and Rochelle report uncertainties of ±5% for loading and
pressure and ±1 K for temperature. These are out-of-fit experimental
comparisons at the tabulated loading and temperature.
[Dugas and Rochelle (2011), Table 1 and Data Interpretation](https://doi.org/10.1021/je101234t) ·
[2013 correction](https://doi.org/10.1021/je400717h)

| T (K) | α | Dugas p* (Pa) | P0 | PAS′ | PAS″ | PAS′w |
| --- | --- | --- | --- | --- | --- | --- |
| 313.15 | 0.351 | 77 | 68 | 82 | 85 | 91 |
| 313.15 | 0.432 | 465 | 274 | 364 | 377 | 370 |
| 313.15 | 0.496 | 4,216 | 1,474 | 2,218 | 2,327 | 1,737 |
| 333.15 | 0.351 | 660 | 464 | 601 | 626 | 645 |
| 333.15 | 0.432 | 3,434 | 1,732 | 2,430 | 2,515 | 2,349 |
| 333.15 | 0.496 | 16,157 | 7,293 | 10,907 | 11,326 | 8,619 |

At α = 0.496, the PAS′ deficits of 47.4% and 32.5% grow to 58.8% and
46.7% at the two temperatures. The six-state AARD rises from 24.4% to
29.6%. A steep pressure dependence on loading contributes uncertainty to
these fixed-loading comparisons. The pressure deviations in both fitted
windows describe calibration. [Exact Dugas predictions and deviations](dugas.csv) ·
[VLE source reconciliation](../../../../../docs/scientific/research/mea-vle-reconciliation.md)

## Starts and numerical checks

Both starts reached the relative cost-change tolerance and passed the
objective replay. Their objective and pressure differences are below
the precision of the tables, so the reported PAS′w column uses the
PAS′-endpoint start, the first declared start. The projected-gradient
diagnostic is about 1.8 × 10⁻⁴ at both endpoints against the separate
optimizer setting of 10⁻⁸. The starts give the same active bounds and
pressure metrics at the displayed precision. Exact stationarity and
global optimality remain unverified.

| PAS′w start | Initial objective | Replayed objective | Iterations | Solver stop | Replay | Fit time (s) |
| --- | --- | --- | --- | --- | --- | --- |
| PAS′ endpoint | 237.68977034 | 216.92127485 | 43 | converged | pass | 183.5 |
| E | 321.04777308 | 216.92127485 | 50 | converged | pass | 207.9 |

All 834 fitted-row replays and 808 retained pressure scores across
the two starts and two scoring conventions met their equilibrium
tolerances. A separate calculation reproduced the objectives and the
group statistics from the retained rows. The manuscript display check
exited 0. The independent #450 review reproduced the retained results.
Investigator promotion remains open. Phase screens, DEA and AMP refits, and
changes to reported results or manuscript text were outside its scope.
[Start diagnostics](starts.csv) · [Individual objective residuals](objective-residuals.csv)
