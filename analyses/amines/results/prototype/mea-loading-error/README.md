# Loading uncertainty in the MEA CO₂ pressure objective

[Issue #450](https://github.com/tannerpolley/Amine-Thermodynamics/issues/450) asks
whether propagating loading uncertainty into the pressure residual reduces
the loss of agreement with the original Hilliard and Jou data when both
operating windows enter the fit. All calculations use the reported MEA
chemistry, bounds and Engine wheel W. The comparisons use nominal 30 wt%
unloaded MEA, the source temperatures and concentrations, and loading α in
mol CO₂ per mol MEA. The exception is Kiepe's amine-free CO₂–water binary
total pressure.

The loading-error scale leaves the original-source trade-off in place. PAS′
raises Hilliard AARD from 8.5% to 23.0% and Jou AARD from 18.1% to 36.8%
relative to P0′ on the same GC-first coordinates. These ratios, 2.70 and
2.03, both exceed #450’s factor-of-two threshold. PAS″ reduces pooled
absorber AARD further, to 16.6%, and takes the original Hilliard and Jou
errors to 27.1% and 42.7%. The median log-pressure scale remains close to
0.30 for most hot sources, while the median original Hilliard and Jou
scales rise to 0.317 and 0.360.

## Jou loading choices at the reported parameters

The first ten rows below use the mean of the two loadings in the
[original Jou CSV](../../../../../data/reference/MEA/observations/vapor_liquid_equilibrium/Jou_1995_VLE.csv).
The three overlapping #450 and manuscript held-out rows retain the arithmetic mean.
The two dual-loading rows used only in #450 use GC. The source values are from
[Jou et al., Table 2, pp. 143–144](https://doi.org/10.1002/cjce.5450730116).
The Zotero PDF attachment `VF5GM23T` matches the SHA-256 in the
[additional-state transcription](../../../../../data/reference/MEA/observations/vapor_liquid_equilibrium/Jou_1995_VLE_additional_states.csv).
The original transcription stores 34.0 kPa for the 333.15 K state printed at 34.1 kPa.
Both sensitivity rules retain that pressure.

| Population | T (K) | pCO₂ (kPa) | GC α | BaCO₃ α | Retained α | Rule |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Fitted | 313.15 | 0.604 | 0.461 | 0.486 | 0.4735 | arithmetic mean |
| Fitted | 313.15 | 103 | 0.646 | 0.638 | 0.642 | arithmetic mean |
| Fitted | 333.15 | 34 | 0.565 | 0.557 | 0.561 | arithmetic mean |
| Fitted | 333.15 | 82 | 0.575 | 0.583 | 0.579 | arithmetic mean |
| Fitted | 333.15 | 282 | 0.642 | 0.694 | 0.668 | arithmetic mean |
| Manuscript held out | 353.15 | 235 | 0.576 | 0.581 | 0.5785 | arithmetic mean |
| Manuscript held out | 353.15 | 958 | 0.680 | 0.698 | 0.689 | arithmetic mean |
| Manuscript held out, #450 addition | 373.15 | 909 | 0.605 | 0.622 | 0.6135 | arithmetic mean |
| Manuscript held out, #450 addition | 393.15 | 122 | 0.403 | 0.420 | 0.4115 | arithmetic mean |
| Manuscript held out, #450 addition | 393.15 | 2804 | 0.644 | 0.634 | 0.639 | arithmetic mean |
| #450 only | 393.15 | 9770 | 0.780 | 0.783 | 0.78 | GC |
| #450 only | 393.15 | 5809 | 0.719 | 0.722 | 0.719 | GC |

The means are already stored in `Jou_1995_VLE.csv`. The
[canonical-data builder](../../../../../scripts/build_canonical_vle_dataset.py)
carries its loading column into the canonical observations.
The [historical declarations](../../../../mea_parameter_bundle/results/adoption-297/historical-spec/declarations.toml)
bind the 17 fitted Jou states. [MEA pressure additions](../../../mea.py)
bind the canonical comparison states using `source_feed_request`.
For the additional Table 2 rows, the previous prototype chose GC wherever
available and BaCO₃ otherwise when assembling its
[inventory](../mea-rich-stripper/inventory.csv).

Changing the analytical feed at the reported parameters, with temperature,
unloaded solvent composition and observed pressure fixed, gives these
pressure AARDs.

| Jou population | N | Retained (%) | GC first (%) | Arithmetic mean when both exist (%) |
| --- | ---: | ---: | ---: | ---: |
| Fitted | 17 | 16.67 | 17.81 | 16.67 |
| Manuscript held out | 31 | 17.75 | 18.49 | 17.75 |
| All manuscript | 48 | 17.37 | 18.25 | 17.37 |
| #450 stripper comparisons | 29 | 35.44 | 35.92 | 35.42 |

Both alternatives use the single stated loading when only one exists. The
mean rule reproduces the printed manuscript metrics for the affected rows.
GC first would change the printed Jou source AARD from **17.4% to 18.2%** and
the pooled fitted pressure AARD from **11.3% to 11.7%** in the main text
(**11.34% to 11.75%** in the table). The held-out 353 K AARD would change
from **26.4% to 26.7%**, the full held-out absorber table from **27.31% to
27.45%**, and the stripper AARD from **29.9% to 30.1%**. The six-source
stripper subset in the supplement would change from **30.18% to 30.44%**.
The fitted pressure contribution to the objective would rise from
**5.615 to 6.414** and the total from **152.932 to 153.731**. These are
counterfactual scores at fixed parameters. [Pressure source table](../../../../../docs/scientific/latex/tables/pressure_sources.tex)
· [Temperature band table](../../../../../docs/scientific/latex/tables/supplement-temperature-bands.tex)
· [Exact scores](jou-loading-rule-summary.csv)

## Loading-error refits

P0′ fits the 307 reported observations. PAS′ adds the same 23 absorber and 87
stripper observations as [the first #450 prototype](../mea-rich-stripper/README.md).
The absorber window covers 313–333 K and α = 0.35–0.50. The stripper window
uses the inventory's hot partial pressures from 373.15 to 393.15 K, α from
0.00333 to 0.941. The 39 Kiepe rows are CO₂–water binary total pressures with
their own weights, 1/39. The eight Vinjarapu observations are addition
enthalpies measured at a specified pressure. Both use their reported residuals and weights.

For each loaded CO₂ pressure, the objective contribution is
`0.5 * log(p_model / p_obs)^2 / s^2` with
`s = hypot(0.30, slope * sigma_alpha)`. The existing least-squares
interface uses log-ratio residuals and row weight `1 / s^2`, which
implements the requested expression directly. A centered difference of
log bubble-point CO₂ pressure at α ± 0.00005 gives the slope at the reported
parameters and GC-first Jou loading. It changes only the CO₂ analytical feed
while holding solvent basis and temperature fixed. Repeating with α ± 0.0001
changed the resulting scales by less than 0.001%. The scales stay fixed at both
starts and throughout each fit.

The [reconciliation](../../../../../docs/scientific/research/mea-vle-reconciliation.md)
gives 2% of loading for Hilliard and Ma’mun, 0.006 mol/mol for Tong,
and 2% for Jou GC or 3% for Jou BaCO₃ when GC is unavailable. The Jou method
errors come from a check below α = 0.3 in Jou p. 142. The prototype
uses those relative errors at every retained loading. Idris uses its
individual Table 2 values. Wagner uses its individual Table 6 CO₂ molality
uncertainties (0.001–0.003 mol/kg) divided by the corresponding MEA molality.
Aronu and Xu have no stated loading uncertainty in the reconciliation, so
both use the requested 0.01 mol/mol. The scales range from 0.300 to 0.782.
The 0.30 term is the original chosen scale and the additional term is a
first-order propagation of local loading uncertainty. A systematic offset
would shift the effective loading for a whole source or region.
[Individual pressures, slopes and weights](pressure-scales.csv)

Wheel W is from [Engine main commit `c8867574`](https://github.com/tannerpolley/epcsaft/commit/c8867574c4d1dc4f9f35ff9f2186a13c3208c1d3),
SHA-256 `48309bb7e9ccbab1f436c4e294a873e745c368bbe57e8cf14f113ad75cbb574c`.
E starts at the reported endpoint and B at the reported #427 alternate
physical vector, expressed on the same chart as E. Each arm ran as one user
service restricted to cores 0–2 using the controls of the first prototype.
The [fit attempt and replay](../../../fit.py) were used for both starts.

The optional PAS″ uses PAS′ observations and raises σ_α to at least
0.025 mol/mol for the source and temperature windows named in the
reconciliation. I used the midpoint of its 0.02–0.03 mol/mol range as a
sensitivity value. This raises the scale on 12 Hilliard and four Jou
absorber-region rows, 25 hot Jou rows and all 15 hot Xu rows. Four hot
Jou rows already exceed the floor with the stated BaCO₃ uncertainty.
All 14 included Wagner rows are below 0.50 loading.
[Exact PAS″ scales and weights](pressure-scales-PAS-double-prime.csv)

## Pressure results

The pressure comparisons below evaluate every arm on the same GC-first
coordinates. P0 and PAS use their archived parameters and objectives.
Only the Jou rows with a changed loading require a new pressure at those
two endpoints. The reported-loading scores are also retained in the CSVs
for comparison with the first #450 prototype. Objective values use each
arm's own rows and weights.

| Arm | Start | Rows | Objective | Absorber AARD (%) | Stripper AARD (%) | Dugas AARD (%) |
| --- | --- | --- | --- | --- | --- | --- |
| P0 | E | 307 | 152.9324 | 34.7 | 35.2 | 42.1 |
| PAS | E | 417 | 254.1849 | 18.8 | 23.1 | 25.8 |
| P0′ | E | 307 | 151.8540 | 33.7 | 34.9 | 41.1 |
| PAS′ | E | 417 | 237.6898 | 17.4 | 23.2 | 24.4 |
| PAS″ | E | 417 | 221.3052 | 16.6 | 23.5 | 22.7 |

Each cell gives AARD / signed bias in percent. Signed bias is the
mean of 100 × (calculated − observed) / observed. Kiepe uses amine-free
CO₂–water binary total pressure. Every other row uses CO₂ partial pressure.

| Group | Source | N | P0 | PAS | P0′ | PAS′ | PAS″ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Absorber | All rows | 23 | 34.7 / -34.1 | 18.8 / -13.7 | 33.7 / -33.0 | 17.4 / -12.1 | 16.6 / -8.8 |
| Absorber | Aronu | 15 | 37.0 / -37.0 | 18.5 / -16.2 | 35.9 / -35.9 | 16.9 / -14.6 | 15.8 / -11.3 |
| Absorber | Idris | 6 | 21.6 / -19.2 | 12.7 / +1.4 | 20.9 / -18.1 | 12.2 / +2.2 | 12.7 / +6.1 |
| Absorber | Wagner | 2 | 56.6 / -56.6 | 39.6 / -39.6 | 55.5 / -55.5 | 36.7 / -36.7 | 33.9 / -33.9 |
| Stripper | All rows | 87 | 35.2 / -31.3 | 23.1 / -5.1 | 34.9 / -30.9 | 23.2 / -4.6 | 23.5 / -0.8 |
| Stripper | Jou | 29 | 35.9 / -26.6 | 38.2 / -2.2 | 35.5 / -26.2 | 37.8 / -0.9 | 40.8 / +3.4 |
| Stripper | Ma’mun | 19 | 38.7 / -38.7 | 13.6 / -13.6 | 38.5 / -38.5 | 14.1 / -14.1 | 10.5 / -10.3 |
| Stripper | Tong | 12 | 37.9 / -37.9 | 13.3 / -11.4 | 37.5 / -37.5 | 13.7 / -11.3 | 12.1 / -8.4 |
| Stripper | Wagner | 12 | 28.4 / -28.4 | 11.3 / +0.0 | 28.3 / -28.3 | 11.2 / -0.6 | 12.2 / +4.5 |
| Stripper | Xu | 15 | 32.5 / -28.0 | 23.2 / +1.2 | 32.0 / -27.3 | 23.6 / +2.1 | 24.5 / +5.0 |
| Existing fitted | Hilliard | 30 | 8.3 / -3.7 | 20.3 / +18.0 | 8.5 / -2.5 | 23.0 / +21.0 | 27.1 / +27.0 |
| Existing fitted | Jou | 17 | 17.8 / +5.9 | 33.0 / +27.8 | 18.1 / +8.3 | 36.8 / +34.6 | 42.7 / +41.1 |
| Existing fitted | Kiepe | 39 | 2.7 / +0.3 | 2.7 / +0.3 | 2.7 / +0.3 | 2.7 / +0.3 | 2.7 / +0.3 |

### Original group AARD ratios

Each ratio compares the source to the named original-observation fit using
the same GC-first coordinates. #450 uses a factor-of-two comparison.

| Group | PAS/P0 | PAS′/P0 | PAS′/P0′ | PAS″/P0′ |
| --- | --- | --- | --- | --- |
| Hilliard | 2.44 | 2.77 | 2.70 | 3.17 |
| Jou | 1.85 | 2.06 | 2.03 | 2.36 |
| Kiepe | 1.00 | 1.00 | 1.00 | 1.00 |

[Exact ratios in both loading conventions](original-group-ratios.csv)

## Parameter movement

Each cell gives the movement from the reported value in reported conditional
standard errors, followed by the endpoint value. A dash marks a coordinate
whose reported fit is on a bound and has no conditional standard error.
These local error estimates describe the reported objective and its active
bounds.

| Parameter | Reported | Conditional SE | PAS | P0′ | PAS′ | PAS″ |
| --- | --- | --- | --- | --- | --- | --- |
| MEACOO⁻–water kᵢⱼ | -0.16606 | 0.09962 | +1.43 (-0.023143) | -0.10 (-0.17624) | +1.41 (-0.025908) | +1.15 (-0.051512) |
| MEAH⁺–water kᵢⱼ | -0.24595 | 0.1073 | -2.37 (-0.5, lower) | +0.15 (-0.22946) | -2.37 (-0.5, lower) | -2.37 (-0.5, lower) |
| MEACOO⁻–MEAH⁺ kᵢⱼ | -1 | — | — (-1, lower) | — (-1, lower) | — (-1, lower) | — (-1, lower) |
| MEAH⁺–water reciprocal-T slope (K) | 108.62 | 32.6 | +2.85 (201.43) | +0.01 (109.1) | +2.66 (195.29) | +2.97 (205.61) |
| MEAH⁺ σ (Å) | 5.0109 | 0.614 | -0.73 (4.5602) | -0.09 (4.9574) | -0.77 (4.5408) | -0.98 (4.4066) |
| **MEACOO⁻ σ (Å)** | 5.2002 | 0.6041 | +0.55 (5.5331) | +0.09 (5.2532) | +0.58 (5.5497) | +0.72 (5.6375) |
| MEA–water kᵢⱼ | -0.088312 | 0.00167 | +0.15 (-0.088067) | +0.09 (-0.08817) | +0.10 (-0.088146) | +0.14 (-0.088077) |
| MEA–water reciprocal-T slope (K) | -5.3829 | 2.358 | +0.48 (-4.2565) | +0.07 (-5.2188) | +0.39 (-4.4584) | +0.41 (-4.4163) |
| MEAH⁺ ε/kB (K) | 179.57 | 33.57 | -0.68 (156.8) | +0.19 (186.08) | -0.59 (159.87) | -0.44 (164.71) |
| **MEACOO⁻ ε/kB (K)** | 203.87 | 39.45 | +0.42 (220.28) | -0.11 (199.62) | +0.32 (216.39) | +0.04 (205.53) |
| HCO₃⁻–MEAH⁺ kᵢⱼ | 1 | — | — (-1, lower) | — (1, upper) | — (-1, lower) | — (-1, lower) |

The bold rows are the two MEA carbamate donor quantities that both
DEA and AMP use. DEA scales the diameter and AMP uses it as a lower bound.
Both fix the dispersion energy to the MEA value. AMP also fixes its
carbamate–water interaction to the MEA value, and the DEA transfer
declaration uses the MEA cation–bicarbonate interaction.
[Transfer declarations](../../../fit.py) · [All parameter values and bounds](parameters.csv)

## Dugas zero-flux pressure

The six Dugas points use 7 mol MEA per kg water. Pressures are in Pa and
loading is in mol CO₂ per mol MEA. Dugas and Rochelle give loading and
pressure uncertainties of ±5% and a temperature uncertainty of ±1 K.
[Experimental methods and observations](https://doi.org/10.1021/je101234t) · [2013 correction](https://doi.org/10.1021/je400717h)

| T (K) | α | Dugas p* (Pa) | P0 | PAS | P0′ | PAS′ | PAS″ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 313.15 | 0.351 | 77 | 68 | 82 | 68 | 82 | 85 |
| 313.15 | 0.432 | 465 | 274 | 360 | 279 | 364 | 377 |
| 313.15 | 0.496 | 4,216 | 1,474 | 2,077 | 1,517 | 2,218 | 2,327 |
| 333.15 | 0.351 | 660 | 464 | 602 | 468 | 601 | 626 |
| 333.15 | 0.432 | 3,434 | 1,732 | 2,398 | 1,760 | 2,430 | 2,515 |
| 333.15 | 0.496 | 16,157 | 7,293 | 10,343 | 7,473 | 10,907 | 11,326 |

## Fit starts and numerical checks

E is selected when the two replayed costs tie within the reported relative
function tolerance of 10⁻¹⁰. The diagnostics also record projected-gradient
magnitudes against the separate 10⁻⁸ optimizer setting.

| Arm | Start | Objective | Iterations | Solver stop | Replay | Fit time (s) |
| --- | --- | --- | --- | --- | --- | --- |
| P0 | E | 152.93240227 | 0 | converged | pass | 3.7 |
| P0 | B | 152.93240227 | 57 | converged | pass | 97.9 |
| PAS | E | 254.18485797 | 53 | converged | pass | 150.1 |
| PAS | B | 254.18485797 | 54 | converged | pass | 168.8 |
| P0′ | E | 151.85395717 | 23 | converged | pass | 37.2 |
| P0′ | B | 151.85395718 | 46 | converged | pass | 79.1 |
| PAS′ | E | 237.68977034 | 37 | converged | pass | 128.5 |
| PAS′ | B | 237.68977034 | 54 | converged | pass | 191.3 |
| PAS″ | E | 221.30519828 | 48 | converged | pass | 160.9 |
| PAS″ | B | 221.30519828 | 57 | converged | pass | 210.0 |

[Start diagnostics](starts.csv) · [Objective residuals and their equilibrium results](objective-residuals.csv)
· [Exact pressure results](pressure.csv) · [Source and window statistics](pressure-summary.csv)
· [Dugas results for each start](dugas.csv)


All six new starts reached the cost-change tolerance and replayed their
objectives. All 2,282 fitted rows across those starts returned their
declared quantity at the equilibrium tolerance. Across starts within an
arm, the largest differences were 0.0006 percentage points in pressure
AARD, 0.00034 of a reported standard error, and 0.03 Pa in a Dugas pressure.
The projected-gradient condition missed its target. The cross-prototype
stationarity review found the 10⁻⁸ gradient miss immaterial at reporting
precision. All starts met the 10⁻¹⁰ relative cost-change tolerance, the
maximum interior |gᵢ| SEᵢ was 5.8 × 10⁻⁴ objective units, the largest multi-
start pressure AARD spread was 0.0013 percentage points, and all active-
bound KKT signs were satisfied. Exact stationarity and global optimality
remain unverified.

A separate reduction from the CSV rows reproduced the slopes, weights,
objective values, source

statistics and factor-of-two ratios. The manuscript display check exited 0.

The retained Dugas comparison is experimental evidence outside the
fitting objective. PAS″ gives the lowest six-state AARD, 22.7%, and is
still 44.8% and 29.9% below the measured pressures at 0.496 loading.
Agreement in the two added windows for PAS′ and PAS″ is calibration
evidence. The comparison tests the combination of GC-first loading and
loading-error weighting. It leaves the separate effect of each change on
the fitted parameters unresolved. An isolated GC-first fixed-scale
refit, new PA and PS fits, DEA and AMP refits, and phase screens were
outside this calculation. The independent #450 review reproduced the
retained results. Investigator promotion remains open.
