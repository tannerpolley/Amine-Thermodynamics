# Correlated parameters and active bounds in the amine fits

The five arms use wheel W and the reported weights, with 307 MEA rows and 277 MDEA rows. The objective is half the sum of squared weighted residuals. Weighted RMSE is √(2C/N). Pressure AARD uses matched observations within each source group, with the same supplementary MEA pressure populations as the reported tables.

R divides the mean absolute change in prediction by the mean reported error. A divides the mean refit error by that same denominator. The property rows come from the fit declarations and include MDEA Kuranov row 72. #424 groups by source, role, property, species and temperature band (≤353.2 K, ≥370 K, or between) and requires at least five pairs.

[Issue #446 design and owner decisions](https://github.com/tannerpolley/Amine-Thermodynamics/issues/446)

## M1 shared ion diameter

Objective 152.932402270 → 152.957459942. ΔC = +0.025058, z = 0.2210. Weighted RMSE 0.998149 → 0.998231. The design's linear estimate of ΔC was 0.012. **Equivalent.** Screen not triggered.

[Nesting check](../../mea/shared-ion-diameter/fit/nesting.json) passed. [Starts](../../mea/shared-ion-diameter/starts/summary.json.gz), [selected fit](../../mea/shared-ion-diameter/fit/selection.json), and [paired property and pressure values](../../mea/shared-ion-diameter/properties/summary.json.gz).

| Quantity | Role and group | Paired / declared | Reported | Refit | R | A |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Pressure AARD (%) | comparison only · Aronu2011 (15 wt% MEA) | 33 / 33 | 44.26 | 44.32 | — | — |
| Pressure AARD (%) | comparison only · Aronu2011 (45 wt% MEA) | 37 / 37 | 46.89 | 46.89 | — | — |
| Pressure AARD (%) | comparison only · Jou1995 (30 wt% MEA) | 8 / 14 | 13.92 | 12.95 | — | — |
| Pressure AARD (%) | fitted · Hilliard + Jou | 47 / 47 | 11.34 | 11.33 | — | — |
| Pressure AARD (%) | fitted · Hilliard2008 | 30 / 30 | 8.31 | 8.36 | — | — |
| Pressure AARD (%) | fitted · Jou1995 | 17 / 17 | 16.67 | 16.56 | — | — |
| Pressure AARD (%) | fitted · Kiepe | 39 / 39 | 2.67 | 2.67 | — | — |
| Pressure AARD (%) | not fitted · Aronu2011 | 36 / 36 | 31.65 | 31.59 | — | — |
| Pressure AARD (%) | not fitted · Hilliard2008 | 1 / 1 | 0.57 | 1.42 | — | — |
| Pressure AARD (%) | not fitted · Idris2014 | 10 / 10 | 21.03 | 20.99 | — | — |
| Pressure AARD (%) | not fitted · Jou1995 | 31 / 31 | 17.75 | 17.62 | — | — |
| Pressure AARD (%) | not fitted · Mamun2005 | 19 / 19 | 38.66 | 38.45 | — | — |
| Pressure AARD (%) | not fitted · Nominal 30 wt% MEA at T ≤ 353.2 K | 69 / 69 | 27.31 | 27.20 | — | — |
| Pressure AARD (%) | not fitted · Wagner2013 | 23 / 23 | 31.84 | 31.54 | — | — |
| Pressure AARD (%) | not fitted · Xu2011 | 15 / 15 | 32.54 | 32.18 | — | — |
| amount_ratio (1) | fitted · other sources · bicarbonate-anion, carbamate-anion, carbonate-anion, protonated-monoethanolamine · absorber | 6 / 6 | 0.036793 | 0.036798 | 0.00072576 | 1.0001 |
| equilibrium_isobaric_heat_capacity (relative) | fitted · other sources · absorber | 4 / 4 | 0.030236 | 0.030666 | 0.014218 | 1.0142 |
| heat (kJ/mol) | fitted · common149 · absorber | 8 / 8 | 1.6795 | 1.6773 | 0.0093987 | 0.99866 |
| mole_fraction (1) | fitted · other sources · bicarbonate-anion, carbamate-anion, carbonate-anion, monoethanolamine, protonated-monoethanolamine · absorber | 11 / 11 | 0.0023041 | 0.0022892 | 0.010572 | 0.99353 |
| mole_fraction (1) | fitted · other sources · water · between | 3 / 3 | 0.00046137 | 0.0004566 | 0.017488 | 0.98966 |
| mole_fraction (1) | fitted · common149 · carbamate-anion · absorber | 36 / 36 | 0.0019498 | 0.0019491 | 0.0069496 | 0.99967 |
| mole_fraction (1) | fitted · common149 · monoethanolamine · absorber | 18 / 18 | 0.0034329 | 0.0034393 | 0.0018618 | 1.0019 |
| mole_fraction (1) | fitted · common149 · monoethanolamine, protonated-monoethanolamine · absorber | 18 / 18 | 0.0013221 | 0.0013243 | 0.015676 | 1.0017 |
| mole_fraction (1) | fitted · common149 · protonated-monoethanolamine · absorber | 18 / 18 | 0.0028155 | 0.0028156 | 7.3114e-05 | 1 |
| mole_fraction (1) | fitted · Cai · water · stripper | 22 / 22 | 0.016473 | 0.016478 | 0.0019916 | 1.0003 |
| partial_pressure (relative) | fitted · common149 · carbon-dioxide · absorber | 47 / 47 | 0.11335 | 0.11328 | 0.025672 | 0.99939 |
| phase_density (relative) | fitted · CO2-free density · absorber | 5 / 5 | 0.00031166 | 0.00031024 | 0.0079931 | 0.99542 |
| phase_density (relative) | fitted · loaded density · absorber | 47 / 47 | 0.0015413 | 0.0015858 | 0.053466 | 1.0289 |
| pressure (relative) | fitted · Kiepe · absorber | 21 / 21 | 0.024976 | 0.024976 | 0 | 1 |
| pressure (relative) | fitted · Kiepe · stripper | 18 / 18 | 0.028636 | 0.028636 | 0 | 1 |
| temperature (K) | fitted · other sources · between | 3 / 3 | 0.67335 | 0.67338 | 0.0053116 | 1.0001 |
| temperature (K) | fitted · Cai · stripper | 22 / 22 | 1.5976 | 1.5992 | 0.0037417 | 1.001 |

Start results (objective, optimizer status and class)

- [E](../../mea/shared-ion-diameter/fit/E.json.gz) 152.957459942, converged, same minimum.
- [A](../../mea/shared-ion-diameter/fit/A.json.gz) 152.957459942, converged, same minimum.
- [B](../../mea/shared-ion-diameter/fit/B.json.gz) 152.957459942, converged, same minimum.
- [LHS-21](../../mea/shared-ion-diameter/fit/LHS-21.json.gz) 152.957459943, converged, same minimum.

Parameter values and conditional standard errors from the two charts

- `pair/carbamate-anion/water/k_ij` -0.16606 ± 0.099624 → -0.15415 ± 0.09295.
- `pair/protonated-monoethanolamine/water/k_ij` -0.24595 ± 0.10733 → -0.25691 ± 0.10163.
- `pair/carbamate-anion/protonated-monoethanolamine/k_ij` -1 (lower bound) → -1 (lower bound).
- `pair/protonated-monoethanolamine/water/k_ij/reciprocal_temperature_slope` 108.62 ± 32.602 → 104.86 ± 17.451.
- `component/protonated-monoethanolamine/segment_diameter` 5.0109 ± 0.61401 → 5.1047 ± 0.023976.
- `pair/monoethanolamine/water/k_ij` -0.088312 ± 0.0016698 → -0.08853 ± 0.001011.
- `pair/monoethanolamine/water/k_ij/reciprocal_temperature_slope` -5.3829 ± 2.3581 → -5.6403 ± 1.7424.
- `component/protonated-monoethanolamine/dispersion_energy_over_k` 179.57 ± 33.574 → 175.82 ± 29.176.
- `component/carbamate-anion/dispersion_energy_over_k` 203.87 ± 39.45 → 209.13 ± 36.065.
- `pair/bicarbonate-anion/protonated-monoethanolamine/k_ij` 1 (upper bound) → 1 (upper bound).
- `component/carbamate-anion/segment_diameter` 5.2002 ± 0.60411 → 5.1047 ± 0.023976.

## D1 neutral cation dispersion

Objective 17.465058013 → 17.482393106. ΔC = +0.017335, z = 0.5167. Weighted RMSE 0.355108 → 0.355284. The design's linear estimate of ΔC was 0.028. **Equivalent.** Screen not triggered.

[Nesting check](../../mdea/neutral-cation-dispersion/fit/nesting.json) passed. [Starts](../../mdea/neutral-cation-dispersion/starts/summary.json.gz), [selected fit](../../mdea/neutral-cation-dispersion/fit/selection.json), and [paired property and pressure values](../../mdea/neutral-cation-dispersion/properties/summary.json.gz).

| Quantity | Role and group | Paired / declared | Reported | Refit | R | A |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Pressure AARD (%) | fitted · Kim | 61 / 61 | 1.36 | 1.36 | — | — |
| Pressure AARD (%) | fitted · Kuranov | 66 / 66 | 4.21 | 4.16 | — | — |
| Pressure AARD (%) | fitted · Kuranov-binary | 4 / 4 | 1.71 | 1.71 | — | — |
| Pressure AARD (%) | not fitted · Ermatchkov | 101 / 101 | 27.45 | 27.35 | — | — |
| Pressure AARD (%) | not fitted · Kuranov-393K | 1 / 1 | 3.74 | 3.73 | — | — |
| Pressure AARD (%) | not fitted · Kuranov-413K | 11 / 11 | 4.74 | 4.77 | — | — |
| Pressure AARD (%) | not fitted · Sedighi | 15 / 15 | 78.13 | 77.53 | — | — |
| Pressure AARD (%) | not fitted · Xiao | 20 / 20 | 17.58 | 17.73 | — | — |
| Pressure AARD (%) | not fitted · corrected-Kamps | 28 / 28 | 13.52 | 14.33 | — | — |
| amount_ratio (1) | fitted · Jakobsen · bicarbonate-anion, carbonate-anion · absorber | 8 / 8 | 0.031548 | 0.031551 | 0.00011264 | 1.0001 |
| amount_ratio (1) | fitted · Jakobsen · protonated-methyldiethanolamine · absorber | 8 / 8 | 0.05482 | 0.054818 | 0.00013244 | 0.99995 |
| equilibrium_isobaric_heat_capacity (relative) | fitted · Cp · absorber | 33 / 33 | 0.025408 | 0.025491 | 0.0033933 | 1.0033 |
| heat (kJ/mol) | fitted · Carson · absorber | 40 / 40 | 6.4817 | 6.6374 | 0.024018 | 1.024 |
| phase_density (relative) | fitted · loaded-density · absorber | 33 / 33 | 0.0018208 | 0.0018604 | 0.059061 | 1.0217 |
| phase_density (relative) | fitted · unloaded-density · absorber | 16 / 16 | 0.00071946 | 0.0007188 | 0.0032977 | 0.99909 |
| phase_density (relative) | fitted · unloaded-density · stripper | 8 / 8 | 0.0017677 | 0.0017684 | 0.00037949 | 1.0004 |
| pressure (relative) | fitted · Kim · absorber | 40 / 40 | 0.011177 | 0.01121 | 0.0062439 | 1.003 |
| pressure (relative) | fitted · Kuranov · absorber | 37 / 37 | 0.043593 | 0.042221 | 0.064612 | 0.96853 |
| pressure (relative) | fitted · Kim · stripper | 21 / 21 | 0.018135 | 0.018103 | 0.0017941 | 0.99821 |
| pressure (relative) | fitted · Kuranov · stripper | 29 / 29 | 0.040305 | 0.040875 | 0.056003 | 1.0142 |
| pressure (relative) | fitted · other sources · stripper | 4 / 4 | 0.017141 | 0.017143 | 0.00020563 | 1.0001 |
| equilibrium_isobaric_heat_capacity (relative) | not fitted · Cp-60wt · absorber | 6 / 6 | 0.10258 | 0.10278 | 0.0020503 | 1.0019 |
| heat (kJ/mol) | not fitted · Zheng · absorber | 6 / 6 | 2.3401 | 2.3629 | 0.04731 | 1.0098 |
| heat (kJ/mol) | not fitted · other sources · absorber | 6 / 12 | 2.9981 | 2.9947 | 0.036049 | 0.99888 |
| heat (kJ/mol) | not fitted · other sources · stripper | 6 / 12 | 3.1108 | 3.1177 | 0.012988 | 1.0022 |
| mole_fraction (1) | not fitted · Bottinger-bicarbonate-25bar · bicarbonate-anion, carbonate-anion · absorber | 58 / 58 | 0.0026124 | 0.0026117 | 0.00069328 | 0.99971 |
| mole_fraction (1) | not fitted · Bottinger-bicarbonate-5bar · bicarbonate-anion, carbonate-anion · absorber | 58 / 58 | 0.0026052 | 0.0026045 | 0.00072327 | 0.99971 |
| mole_fraction (1) | not fitted · Bottinger-amine-sum-25bar · methyldiethanolamine, protonated-methyldiethanolamine · absorber | 58 / 58 | 0.0044831 | 0.004483 | 2.8547e-05 | 0.99998 |
| mole_fraction (1) | not fitted · Bottinger-amine-sum-5bar · methyldiethanolamine, protonated-methyldiethanolamine · absorber | 58 / 58 | 0.0044824 | 0.0044823 | 2.9471e-05 | 0.99998 |
| partial_pressure (relative) | not fitted · Ermatchkov · carbon-dioxide · absorber | 69 / 69 | 0.24484 | 0.24249 | 0.017505 | 0.99042 |
| partial_pressure (relative) | not fitted · Xiao · carbon-dioxide · absorber | 20 / 20 | 0.17584 | 0.17726 | 0.010381 | 1.0081 |
| partial_pressure (relative) | not fitted · Ermatchkov · carbon-dioxide · stripper | 32 / 32 | 0.3386 | 0.34023 | 0.0074459 | 1.0048 |
| phase_density (relative) | not fitted · density-60wt · absorber | 11 / 11 | 0.012377 | 0.013077 | 0.057883 | 1.0566 |
| pressure (relative) | not fitted · Sedighi · absorber | 15 / 15 | 0.78134 | 0.77528 | 0.0080316 | 0.99224 |
| pressure (relative) | not fitted · corrected-Kamps · absorber | 13 / 13 | 0.10049 | 0.11706 | 0.39727 | 1.1649 |
| pressure (relative) | not fitted · corrected-Kamps · between | 8 / 8 | 0.12275 | 0.13215 | 0.18916 | 1.0766 |
| pressure (relative) | not fitted · Kuranov-413K · stripper | 11 / 11 | 0.047374 | 0.047715 | 0.020959 | 1.0072 |
| pressure (relative) | not fitted · corrected-Kamps · stripper | 7 / 7 | 0.21408 | 0.20466 | 0.044 | 0.956 |
| pressure (relative) | not fitted · other sources · stripper | 1 / 1 | 0.03735 | 0.037323 | 0.00071781 | 0.99928 |

Start results (objective, optimizer status and class)

- [E](../../mdea/neutral-cation-dispersion/fit/E.json.gz) 17.482393106, converged, same minimum.
- [A](../../mdea/neutral-cation-dispersion/fit/A.json.gz) 17.482393106, converged, same minimum.
- [LHS-28](../../mdea/neutral-cation-dispersion/fit/LHS-28.json.gz) 18644.537839795, converged, distinct worse.
- [LHS-46-displaced](../../mdea/neutral-cation-dispersion/fit/LHS-46-displaced.json.gz) 17.482393106, converged, same minimum.

Parameter values and conditional standard errors from the two charts

- `pair/mdea-water/k_ij/a0 / temperature_law_coefficient` -0.087092 ± 0.0044702 → -0.087077 ± 0.0044646.
- `pair/mdea-water/k_ij/a1 / temperature_law_coefficient` 0.00094736 ± 5.8883e-05 → 0.00094799 ± 5.8813e-05.
- `['protonated-methyldiethanolamine', 'carbon-dioxide'] / k_ij` 0.40309 ± 0.032397 → 0.38417 ± 0.0064456.
- `['protonated-methyldiethanolamine', 'water'] / k_ij` -0.32384 ± 0.083158 → -0.27386 ± 0.003976.
- `['protonated-methyldiethanolamine', 'water'] / k_ij_reciprocal_temperature_slope` -16.566 ± 6.7265 → -14.732 ± 5.5996.
- `['protonated-methyldiethanolamine', 'bicarbonate-anion'] / k_ij` -0.044866 ± 0.10401 → -0.082575 ± 0.049709.
- `protonated-methyldiethanolamine / segment_diameter` 3.5957 ± 0.0098611 → 3.593 ± 0.0065537.
- `protonated-methyldiethanolamine / dispersion_energy_over_k` 198.73 ± 45.343 → 228.71 (held).

## M2 wider carbamate interaction

Objective 152.932402270 → 152.217968529. ΔC = -0.714434, z = 1.1799. Weighted RMSE 0.998149 → 0.995815. **Equivalent.** Screen not triggered.

[Nesting check](../../mea/wider-carbamate-interaction/fit/nesting.json) passed. [Starts](../../mea/wider-carbamate-interaction/starts/summary.json.gz), [selected fit](../../mea/wider-carbamate-interaction/fit/selection.json), and [paired property and pressure values](../../mea/wider-carbamate-interaction/properties/summary.json.gz).

| Quantity | Role and group | Paired / declared | Reported | Refit | R | A |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Pressure AARD (%) | comparison only · Aronu2011 (15 wt% MEA) | 33 / 33 | 44.26 | 43.99 | — | — |
| Pressure AARD (%) | comparison only · Aronu2011 (45 wt% MEA) | 37 / 37 | 46.89 | 44.54 | — | — |
| Pressure AARD (%) | comparison only · Jou1995 (30 wt% MEA) | 8 / 14 | 13.92 | 21.06 | — | — |
| Pressure AARD (%) | fitted · Hilliard + Jou | 47 / 47 | 11.34 | 11.36 | — | — |
| Pressure AARD (%) | fitted · Hilliard2008 | 30 / 30 | 8.31 | 7.93 | — | — |
| Pressure AARD (%) | fitted · Jou1995 | 17 / 17 | 16.67 | 17.40 | — | — |
| Pressure AARD (%) | fitted · Kiepe | 39 / 39 | 2.67 | 2.67 | — | — |
| Pressure AARD (%) | not fitted · Aronu2011 | 36 / 36 | 31.65 | 31.95 | — | — |
| Pressure AARD (%) | not fitted · Hilliard2008 | 1 / 1 | 0.57 | 0.10 | — | — |
| Pressure AARD (%) | not fitted · Idris2014 | 10 / 10 | 21.03 | 21.74 | — | — |
| Pressure AARD (%) | not fitted · Jou1995 | 31 / 31 | 17.75 | 16.22 | — | — |
| Pressure AARD (%) | not fitted · Mamun2005 | 19 / 19 | 38.66 | 37.61 | — | — |
| Pressure AARD (%) | not fitted · Nominal 30 wt% MEA at T ≤ 353.2 K | 69 / 69 | 27.31 | 27.19 | — | — |
| Pressure AARD (%) | not fitted · Wagner2013 | 23 / 23 | 31.84 | 31.07 | — | — |
| Pressure AARD (%) | not fitted · Xu2011 | 15 / 15 | 32.54 | 30.85 | — | — |
| amount_ratio (1) | fitted · other sources · bicarbonate-anion, carbamate-anion, carbonate-anion, protonated-monoethanolamine · absorber | 6 / 6 | 0.036793 | 0.036305 | 0.016746 | 0.98674 |
| equilibrium_isobaric_heat_capacity (relative) | fitted · other sources · absorber | 4 / 4 | 0.030236 | 0.032885 | 0.096497 | 1.0876 |
| heat (kJ/mol) | fitted · common149 · absorber | 8 / 8 | 1.6795 | 1.7775 | 0.07424 | 1.0584 |
| mole_fraction (1) | fitted · other sources · bicarbonate-anion, carbamate-anion, carbonate-anion, monoethanolamine, protonated-monoethanolamine · absorber | 11 / 11 | 0.0023041 | 0.0022797 | 0.050419 | 0.98945 |
| mole_fraction (1) | fitted · other sources · water · between | 3 / 3 | 0.00046137 | 0.00043403 | 0.10009 | 0.94076 |
| mole_fraction (1) | fitted · common149 · carbamate-anion · absorber | 36 / 36 | 0.0019498 | 0.0019339 | 0.055394 | 0.99188 |
| mole_fraction (1) | fitted · common149 · monoethanolamine · absorber | 18 / 18 | 0.0034329 | 0.0033751 | 0.030161 | 0.98317 |
| mole_fraction (1) | fitted · common149 · monoethanolamine, protonated-monoethanolamine · absorber | 18 / 18 | 0.0013221 | 0.0013519 | 0.083159 | 1.0225 |
| mole_fraction (1) | fitted · common149 · protonated-monoethanolamine · absorber | 18 / 18 | 0.0028155 | 0.0028049 | 0.003777 | 0.99622 |
| mole_fraction (1) | fitted · Cai · water · stripper | 22 / 22 | 0.016473 | 0.016495 | 0.010894 | 1.0013 |
| partial_pressure (relative) | fitted · common149 · carbon-dioxide · absorber | 47 / 47 | 0.11335 | 0.11355 | 0.25334 | 1.0017 |
| phase_density (relative) | fitted · CO2-free density · absorber | 5 / 5 | 0.00031166 | 0.0003034 | 0.045544 | 0.97349 |
| phase_density (relative) | fitted · loaded density · absorber | 47 / 47 | 0.0015413 | 0.0016854 | 0.25092 | 1.0935 |
| pressure (relative) | fitted · Kiepe · absorber | 21 / 21 | 0.024976 | 0.024976 | 0 | 1 |
| pressure (relative) | fitted · Kiepe · stripper | 18 / 18 | 0.028636 | 0.028636 | 0 | 1 |
| temperature (K) | fitted · other sources · between | 3 / 3 | 0.67335 | 0.67355 | 0.030501 | 1.0003 |
| temperature (K) | fitted · Cai · stripper | 22 / 22 | 1.5976 | 1.6066 | 0.020758 | 1.0056 |

Start results (objective, optimizer status and class)

- [E](../../mea/wider-carbamate-interaction/fit/E.json.gz) 152.217968589, converged, near-equal.
- [A](../../mea/wider-carbamate-interaction/fit/A.json.gz) 152.217968589, converged, near-equal.
- [B](../../mea/wider-carbamate-interaction/fit/B.json.gz) 152.217968590, converged, near-equal.
- [LHS-21](../../mea/wider-carbamate-interaction/fit/LHS-21.json.gz) 152.217968529, converged, same minimum.

The 600 s service limit interrupted LHS-21 before it returned a fit report. Profiling the same start and controls separately returned 150 iterations in 283.6 s. [Recorded timings](../../mea/wider-carbamate-interaction/fit/runtime.json).

Parameter values and conditional standard errors from the two charts

- `pair/carbamate-anion/water/k_ij` -0.16606 ± 0.099624 → 0.052686 ± 0.32166.
- `pair/protonated-monoethanolamine/water/k_ij` -0.24595 ± 0.10733 → -0.23688 ± 0.83666.
- `pair/carbamate-anion/protonated-monoethanolamine/k_ij` -1 (lower bound) → -1.3892 ± 0.31512.
- `pair/protonated-monoethanolamine/water/k_ij/reciprocal_temperature_slope` 108.62 ± 32.602 → 64.563 ± 112.06.
- `component/protonated-monoethanolamine/segment_diameter` 5.0109 ± 0.61401 → 5.5824 ± 0.86133.
- `component/carbamate-anion/segment_diameter` 5.2002 ± 0.60411 → 4.6803 ± 1.0226.
- `pair/monoethanolamine/water/k_ij` -0.088312 ± 0.0016698 → -0.089582 ± 0.0022195.
- `pair/monoethanolamine/water/k_ij/reciprocal_temperature_slope` -5.3829 ± 2.3581 → -6.9011 ± 2.9137.
- `component/protonated-monoethanolamine/dispersion_energy_over_k` 179.57 ± 33.574 → 214.01 ± 547.2.
- `component/carbamate-anion/dispersion_energy_over_k` 203.87 ± 39.45 → 461.11 ± 744.4.
- `pair/bicarbonate-anion/protonated-monoethanolamine/k_ij` 1 (upper bound) → -0.078272 ± 10.529.

## M3 zero ion pair interactions

Objective 152.932402270 → 161.668214045. ΔC = +8.735812, z = 4.1258. Weighted RMSE 0.998149 → 1.026262. **Equivalent.** Screen not triggered.

[Nesting check](../../mea/zero-ion-pair-interactions/fit/nesting.json) passed. [Starts](../../mea/zero-ion-pair-interactions/starts/summary.json.gz), [selected fit](../../mea/zero-ion-pair-interactions/fit/selection.json), and [paired property and pressure values](../../mea/zero-ion-pair-interactions/properties/summary.json.gz).

| Quantity | Role and group | Paired / declared | Reported | Refit | R | A |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Pressure AARD (%) | comparison only · Aronu2011 (15 wt% MEA) | 33 / 33 | 44.26 | 46.52 | — | — |
| Pressure AARD (%) | comparison only · Aronu2011 (45 wt% MEA) | 37 / 37 | 46.89 | 52.43 | — | — |
| Pressure AARD (%) | comparison only · Jou1995 (30 wt% MEA) | 8 / 14 | 13.92 | 22.71 | — | — |
| Pressure AARD (%) | fitted · Hilliard + Jou | 47 / 47 | 11.34 | 15.54 | — | — |
| Pressure AARD (%) | fitted · Hilliard2008 | 30 / 30 | 8.31 | 11.71 | — | — |
| Pressure AARD (%) | fitted · Jou1995 | 17 / 17 | 16.67 | 22.28 | — | — |
| Pressure AARD (%) | fitted · Kiepe | 39 / 39 | 2.67 | 2.67 | — | — |
| Pressure AARD (%) | not fitted · Aronu2011 | 36 / 36 | 31.65 | 30.04 | — | — |
| Pressure AARD (%) | not fitted · Hilliard2008 | 1 / 1 | 0.57 | 11.58 | — | — |
| Pressure AARD (%) | not fitted · Idris2014 | 10 / 10 | 21.03 | 19.63 | — | — |
| Pressure AARD (%) | not fitted · Jou1995 | 31 / 31 | 17.75 | 19.38 | — | — |
| Pressure AARD (%) | not fitted · Mamun2005 | 19 / 19 | 38.66 | 38.21 | — | — |
| Pressure AARD (%) | not fitted · Nominal 30 wt% MEA at T ≤ 353.2 K | 69 / 69 | 27.31 | 26.26 | — | — |
| Pressure AARD (%) | not fitted · Wagner2013 | 23 / 23 | 31.84 | 29.66 | — | — |
| Pressure AARD (%) | not fitted · Xu2011 | 15 / 15 | 32.54 | 31.00 | — | — |
| amount_ratio (1) | fitted · other sources · bicarbonate-anion, carbamate-anion, carbonate-anion, protonated-monoethanolamine · absorber | 6 / 6 | 0.036793 | 0.037991 | 0.03906 | 1.0326 |
| equilibrium_isobaric_heat_capacity (relative) | fitted · other sources · absorber | 4 / 4 | 0.030236 | 0.03008 | 0.024509 | 0.99485 |
| heat (kJ/mol) | fitted · common149 · absorber | 8 / 8 | 1.6795 | 1.5567 | 0.080025 | 0.92686 |
| mole_fraction (1) | fitted · other sources · bicarbonate-anion, carbamate-anion, carbonate-anion, monoethanolamine, protonated-monoethanolamine · absorber | 11 / 11 | 0.0023041 | 0.0022136 | 0.26911 | 0.96072 |
| mole_fraction (1) | fitted · other sources · water · between | 3 / 3 | 0.00046137 | 0.000458 | 0.012185 | 0.99271 |
| mole_fraction (1) | fitted · common149 · carbamate-anion · absorber | 36 / 36 | 0.0019498 | 0.0020248 | 0.20045 | 1.0385 |
| mole_fraction (1) | fitted · common149 · monoethanolamine · absorber | 18 / 18 | 0.0034329 | 0.0037175 | 0.082912 | 1.0829 |
| mole_fraction (1) | fitted · common149 · monoethanolamine, protonated-monoethanolamine · absorber | 18 / 18 | 0.0013221 | 0.0014262 | 0.36088 | 1.0787 |
| mole_fraction (1) | fitted · common149 · protonated-monoethanolamine · absorber | 18 / 18 | 0.0028155 | 0.0027955 | 0.0071302 | 0.99287 |
| mole_fraction (1) | fitted · Cai · water · stripper | 22 / 22 | 0.016473 | 0.016481 | 0.002683 | 1.0005 |
| partial_pressure (relative) | fitted · common149 · carbon-dioxide · absorber | 47 / 47 | 0.11335 | 0.15536 | 0.71287 | 1.3706 |
| phase_density (relative) | fitted · CO2-free density · absorber | 5 / 5 | 0.00031166 | 0.00031111 | 0.0097814 | 0.99823 |
| phase_density (relative) | fitted · loaded density · absorber | 47 / 47 | 0.0015413 | 0.0017472 | 0.23597 | 1.1336 |
| pressure (relative) | fitted · Kiepe · absorber | 21 / 21 | 0.024976 | 0.024976 | 0 | 1 |
| pressure (relative) | fitted · Kiepe · stripper | 18 / 18 | 0.028636 | 0.028636 | 0 | 1 |
| temperature (K) | fitted · other sources · between | 3 / 3 | 0.67335 | 0.67336 | 0.0037105 | 1 |
| temperature (K) | fitted · Cai · stripper | 22 / 22 | 1.5976 | 1.599 | 0.0039345 | 1.0008 |

Start results (objective, optimizer status and class)

- [E](../../mea/zero-ion-pair-interactions/fit/E.json.gz) 161.668214045, converged, same minimum.
- [A](../../mea/zero-ion-pair-interactions/fit/A.json.gz) 161.668214047, converged, same minimum.
- [B](../../mea/zero-ion-pair-interactions/fit/B.json.gz) 161.668214048, converged, same minimum.
- [LHS-21](../../mea/zero-ion-pair-interactions/fit/LHS-21.json.gz) 161.668214048, converged, same minimum.

Parameter values and conditional standard errors from the two charts

- `pair/carbamate-anion/water/k_ij` -0.16606 ± 0.099624 → -0.5 (lower bound).
- `pair/protonated-monoethanolamine/water/k_ij` -0.24595 ± 0.10733 → -0.26297 ± 0.09438.
- `pair/protonated-monoethanolamine/water/k_ij/reciprocal_temperature_slope` 108.62 ± 32.602 → 120.06 ± 43.975.
- `component/protonated-monoethanolamine/segment_diameter` 5.0109 ± 0.61401 → 5.0643 ± 0.80246.
- `component/carbamate-anion/segment_diameter` 5.2002 ± 0.60411 → 5.0186 ± 0.86104.
- `pair/monoethanolamine/water/k_ij` -0.088312 ± 0.0016698 → -0.088437 ± 0.0021695.
- `pair/monoethanolamine/water/k_ij/reciprocal_temperature_slope` -5.3829 ± 2.3581 → -5.5047 ± 2.9071.
- `component/protonated-monoethanolamine/dispersion_energy_over_k` 179.57 ± 33.574 → 173.76 ± 19.201.
- `component/carbamate-anion/dispersion_energy_over_k` 203.87 ± 39.45 → 77.591 ± 19.917.
- `pair/carbamate-anion/protonated-monoethanolamine/k_ij` -1 (lower bound) → 0 (held).
- `pair/bicarbonate-anion/protonated-monoethanolamine/k_ij` 1 (upper bound) → 0 (held).

## M4 neutral cation dispersion

Objective 152.932402270 → 153.875015462. ΔC = +0.942613, z = 1.3553. Weighted RMSE 0.998149 → 1.001221. The design's linear estimate of ΔC was 4.3. **Equivalent.** Screen not triggered.

[Nesting check](../../mea/neutral-cation-dispersion/fit/nesting.json) passed. [Starts](../../mea/neutral-cation-dispersion/starts/summary.json.gz), [selected fit](../../mea/neutral-cation-dispersion/fit/selection.json), and [paired property and pressure values](../../mea/neutral-cation-dispersion/properties/summary.json.gz).

| Quantity | Role and group | Paired / declared | Reported | Refit | R | A |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Pressure AARD (%) | comparison only · Aronu2011 (15 wt% MEA) | 33 / 33 | 44.26 | 43.36 | — | — |
| Pressure AARD (%) | comparison only · Aronu2011 (45 wt% MEA) | 37 / 37 | 46.89 | 46.74 | — | — |
| Pressure AARD (%) | comparison only · Jou1995 (30 wt% MEA) | 8 / 14 | 13.92 | 12.57 | — | — |
| Pressure AARD (%) | fitted · Hilliard + Jou | 47 / 47 | 11.34 | 11.74 | — | — |
| Pressure AARD (%) | fitted · Hilliard2008 | 30 / 30 | 8.31 | 8.86 | — | — |
| Pressure AARD (%) | fitted · Jou1995 | 17 / 17 | 16.67 | 16.82 | — | — |
| Pressure AARD (%) | fitted · Kiepe | 39 / 39 | 2.67 | 2.67 | — | — |
| Pressure AARD (%) | not fitted · Aronu2011 | 36 / 36 | 31.65 | 31.89 | — | — |
| Pressure AARD (%) | not fitted · Hilliard2008 | 1 / 1 | 0.57 | 0.84 | — | — |
| Pressure AARD (%) | not fitted · Idris2014 | 10 / 10 | 21.03 | 20.78 | — | — |
| Pressure AARD (%) | not fitted · Jou1995 | 31 / 31 | 17.75 | 18.08 | — | — |
| Pressure AARD (%) | not fitted · Mamun2005 | 19 / 19 | 38.66 | 39.50 | — | — |
| Pressure AARD (%) | not fitted · Nominal 30 wt% MEA at T ≤ 353.2 K | 69 / 69 | 27.31 | 27.59 | — | — |
| Pressure AARD (%) | not fitted · Wagner2013 | 23 / 23 | 31.84 | 32.63 | — | — |
| Pressure AARD (%) | not fitted · Xu2011 | 15 / 15 | 32.54 | 33.36 | — | — |
| amount_ratio (1) | fitted · other sources · bicarbonate-anion, carbamate-anion, carbonate-anion, protonated-monoethanolamine · absorber | 6 / 6 | 0.036793 | 0.037179 | 0.018538 | 1.0105 |
| equilibrium_isobaric_heat_capacity (relative) | fitted · other sources · absorber | 4 / 4 | 0.030236 | 0.027095 | 0.10388 | 0.89612 |
| heat (kJ/mol) | fitted · common149 · absorber | 8 / 8 | 1.6795 | 1.6034 | 0.061155 | 0.95471 |
| mole_fraction (1) | fitted · other sources · bicarbonate-anion, carbamate-anion, carbonate-anion, monoethanolamine, protonated-monoethanolamine · absorber | 11 / 11 | 0.0023041 | 0.0023703 | 0.052648 | 1.0288 |
| mole_fraction (1) | fitted · other sources · water · between | 3 / 3 | 0.00046137 | 0.00049474 | 0.12282 | 1.0723 |
| mole_fraction (1) | fitted · common149 · carbamate-anion · absorber | 36 / 36 | 0.0019498 | 0.0019678 | 0.058417 | 1.0093 |
| mole_fraction (1) | fitted · common149 · monoethanolamine · absorber | 18 / 18 | 0.0034329 | 0.0033937 | 0.024156 | 0.98857 |
| mole_fraction (1) | fitted · common149 · monoethanolamine, protonated-monoethanolamine · absorber | 18 / 18 | 0.0013221 | 0.0013092 | 0.10612 | 0.99022 |
| mole_fraction (1) | fitted · common149 · protonated-monoethanolamine · absorber | 18 / 18 | 0.0028155 | 0.0028132 | 0.0032757 | 0.99917 |
| mole_fraction (1) | fitted · Cai · water · stripper | 22 / 22 | 0.016473 | 0.016445 | 0.013715 | 0.99827 |
| partial_pressure (relative) | fitted · common149 · carbon-dioxide · absorber | 47 / 47 | 0.11335 | 0.11739 | 0.1117 | 1.0356 |
| phase_density (relative) | fitted · CO2-free density · absorber | 5 / 5 | 0.00031166 | 0.00032 | 0.051375 | 1.0268 |
| phase_density (relative) | fitted · loaded density · absorber | 47 / 47 | 0.0015413 | 0.001344 | 0.32082 | 0.87202 |
| pressure (relative) | fitted · Kiepe · absorber | 21 / 21 | 0.024976 | 0.024976 | 0 | 1 |
| pressure (relative) | fitted · Kiepe · stripper | 18 / 18 | 0.028636 | 0.028636 | 0 | 1 |
| temperature (K) | fitted · other sources · between | 3 / 3 | 0.67335 | 0.6731 | 0.037078 | 0.99963 |
| temperature (K) | fitted · Cai · stripper | 22 / 22 | 1.5976 | 1.5866 | 0.025892 | 0.9931 |

Start results (objective, optimizer status and class)

- [E](../../mea/neutral-cation-dispersion/fit/E.json.gz) 153.875015462, converged, same minimum.
- [A](../../mea/neutral-cation-dispersion/fit/A.json.gz) 153.875015462, converged, same minimum.
- [B](../../mea/neutral-cation-dispersion/fit/B.json.gz) 153.875015456, converged, same minimum.
- [LHS-21](../../mea/neutral-cation-dispersion/fit/LHS-21.json.gz) 153.875015451, converged, same minimum.

Parameter values and conditional standard errors from the two charts

- `pair/carbamate-anion/water/k_ij` -0.16606 ± 0.099624 → -0.31696 ± 0.089491.
- `pair/protonated-monoethanolamine/water/k_ij` -0.24595 ± 0.10733 → -0.072058 ± 0.031463.
- `pair/carbamate-anion/protonated-monoethanolamine/k_ij` -1 (lower bound) → -1 (lower bound).
- `pair/protonated-monoethanolamine/water/k_ij/reciprocal_temperature_slope` 108.62 ± 32.602 → 110.61 ± 27.393.
- `component/protonated-monoethanolamine/segment_diameter` 5.0109 ± 0.61401 → 4.543 ± 0.49994.
- `component/carbamate-anion/segment_diameter` 5.2002 ± 0.60411 → 5.6069 ± 0.37171.
- `pair/monoethanolamine/water/k_ij` -0.088312 ± 0.0016698 → -0.086786 ± 0.0012659.
- `pair/monoethanolamine/water/k_ij/reciprocal_temperature_slope` -5.3829 ± 2.3581 → -3.5737 ± 1.9751.
- `component/carbamate-anion/dispersion_energy_over_k` 203.87 ± 39.45 → 149.78 ± 28.488.
- `pair/bicarbonate-anion/protonated-monoethanolamine/k_ij` 1 (upper bound) → 0.33415 ± 0.65012.
- `component/protonated-monoethanolamine/dispersion_energy_over_k` 179.57 ± 33.574 → 277.17 (held).

The residual variance and standard errors are conditional on each model and its active bounds. These local refits give numerical sensitivities and comparisons against the existing observations. The results await independent review and investigator promotion.
