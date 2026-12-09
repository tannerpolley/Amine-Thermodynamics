# Paper 2 Publication Tables (Unified Round 4 Packet)

Generated deterministically from the Astra-approved unified Paper 2 packet and retained upstream CSV/JSON ledgers.

## Table 1 — Fitted Parameters, Bounds, and Conditional Standard Errors

| System / Arm | Parameter | Unit | Bounds | Value | Cond. SE |
|---|---|---|---|---:|---:|
| **Stage 1 PZ Round 4 liquid model (11 coordinates)** |  |  |  |  |  |
| PZ Round 4 | piperazinium/sigma | Å | [2, 9] | **3.5256** | 0.7681 |
| PZ Round 4 | piperazinium/u | K | [50, 1000] | **98.48** | 31.35 |
| PZ Round 4 | piperazinium/water-k | — | [-1, 0.50] | **-1.0000** | Lower bound |
| PZ Round 4 | carbamate/sigma | Å | [2, 9] | **7.3423** | 0.3683 |
| PZ Round 4 | carbamate/u | K | [50, 1000] | **331.38** | 34.00 |
| PZ Round 4 | carbamate/water-k | — | [-0.50, 0.50] | **-0.0360** | 0.0451 |
| PZ Round 4 | protonated-piperazine-carbamate/sigma | Å | [2, 6] | **5.0105** | 0.2609 |
| PZ Round 4 | protonated-piperazine-carbamate/u | K | [50, 1000] | **675.27** | 10.20 |
| PZ Round 4 | P3 | — | [5.63, 11.63] | **8.7858** | 0.1154 |
| PZ Round 4 | P4 | — | [-13.03, -7.03] | **-10.0978** | 0.1223 |
| PZ Round 4 | P5 | — | [0.65, 6.65] | **3.3559** | 0.0534 |
| **Stage 1 PZ Round 4 four-solid laws (ln K = a + b/T)** |  |  |  |  |  |
| PZ solids | ice (a / b) | — / K | Fixed | 2.6463 / -722.84 | Fixed |
| PZ solids | PZ·6H2O (a / b) | — / K | Unbounded | **29.7426** / **-9049.25** | 1.2099 / 367.65 |
| PZ solids | PZ·½H2O (a / b) | — / K | Unbounded | **-10.8406** / **5141.88** | 1.0140 / 320.19 |
| PZ solids | PZ (a / b) | — / K | Unbounded | **-11.2619** / **5496.20** | 0.9720 / 333.66 |
| **CESAR1 C4-heat selected blend (5 coordinates)** |  |  |  |  |  |
| CESAR1 C4-heat | A-P | — | [-1, 1] | **-0.1882** | 0.0102 |
| CESAR1 C4-heat | AH-HPC | — | [-1, 1] | **-0.2154** | 0.0217 |
| CESAR1 C4-heat | A-PC | — | [-1, 1] | **0.1865** | 0.0348 |
| CESAR1 C4-heat | A-HPC | — | [-1, 1] | **-0.0207** | 0.0090 |
| CESAR1 C4-heat | AH-HPC:s | K | [-300, 300] | **168.41** | 53.79 |
| **MDEA+PZ M2 fitted comparison (4 coordinates; M0 selected)** |  |  |  |  |  |
| MDEA+PZ M2 | MDEA-PZ | — | [-1, 1] | **-0.2393** | 0.0257 |
| MDEA+PZ M2 | MDEA-PZCOO | — | [-1, 1] | **0.2902** | 0.1555 |
| MDEA+PZ M2 | MDEA-PZDC | — | [-1, 1] | **0.2939** | 0.3211 |
| MDEA+PZ M2 | MDEAH-HPZCOO | — | [-1, 1] | **0.2387** | 0.0954 |
| **MEA+MDEA three-pair blend (3 coordinates)** |  |  |  |  |  |
| MEA+MDEA 3-pair | mea-carbamate-anion–protonated-methyldiethanolamine | — | [-1, 1] | **-0.6483** | 0.0594 |
| MEA+MDEA 3-pair | bicarbonate-anion–protonated-methyldiethanolamine | — | [-1, 1] | **-0.7631** | 0.1303 |
| MEA+MDEA 3-pair | monoethanolamine–methyldiethanolamine | — | [-1, 1] | **-0.0248** | 0.0175 |

Notes: Segment diameters tie Debye–Hückel/Born (1.0×) and packing (0.88×) diameters. PZ Round 4 inherits 2 December stability cuts at the Kamps row 68 stock with model-determined cut pressures and 0 Kamps pressure residuals in the objective.

## Table 2 — Calibration vs. Strictly Held-Out VLE & Calorimetry Benchmarks

| System / Arm | Campaign & Observable | Role | Scored/Req. | AARD (%) | Bias (%) | Comparator AARD (%) |
|---|---|---|---:|---:|---:|---|
| PZ Round 4 | Hilliard D.5 P_CO₂ | Calibration | 62/62 | 20.72 | -3.89 | A12: 19.16 |
| PZ Round 4 | Ermatchkov P_CO₂ | Held out | 52/52 | 15.61 | -6.88 | A12: 21.94; Yi: 7.8 |
| PZ Round 4 | Derks P_CO₂ | Held out | 58/58 | 30.29 | +12.90 | A12: 30.28; Yi: 27.9 |
| PZ Round 4 | Xu & Rochelle P_tot | Held out (hot) | 159/159 | 24.29 | -0.55 | A12: 37.40 |
| PZ Round 4 | Xu & Rochelle P_CO₂ (der.) | Held out (hot) | 159/159 | 44.31 | +12.86 | A12: 70.27; Yi: 22.3 |
| PZ Round 4 | Hartono P_CO₂ | Held out | 28/28 | 13.04 | -3.59 | A12: 10.17; Yi: 7.8 |
| PZ Round 4 | Hartono P_tot | Held out | 14/14 | 13.05 | +8.66 | A12: 33.32; Yi: 20.4 |
| PZ Round 4 | Kamps P_totᵃ | Stab. exposure | 94/95 | 50.21 | -48.99 | A12: 42.52; Yi: rej. |
| PZ Round 4 | Hilliard D.2 P_PZ | Part. cal. camp. | 46/46 | 78.35 | -78.35 | A12: 78.32 |
| CESAR1 C4-heat | Hartono 2013 unloaded P | Calibration | 36/36 | 1.14 | -0.34 | C0: 2.12; A12 C5: 1.15 |
| CESAR1 C4-heat | Hartono 2021 P_CO₂ | Calibration | 43/43 | 23.53 | +8.50 | C0: 109.78; A12 C5: 25.04 |
| CESAR1 C4-heat | Hartono 2021 ΔH_abs | Calibration | 44/44 | 13.99 | -2.73 | C0: 18.46; A12 C5: 17.04 |
| CESAR1 C4-heat | Hartono 2021 P_tot | Cal. campaign | 79/79 | 24.55 | -23.04 | C0: 14.83; A12 C5: 29.80 |
| CESAR1 C4-heat | Morlando P_tot (in-range) | Held out | 236/236 | 16.66 | -15.38 | C0: 12.89; A12 C5: 19.69 |
| CESAR1 C4-heat | Morlando ΔH_abs | Held out | 128/128 | 18.58 | -14.15 | C0: 28.13; A12 C5: 21.26 |
| CESAR1 C4-heat | Brúder P_CO₂ | Held out | 49/49 | 36.86 | +7.36 | C0: 74.32; A12 C5: 42.13 |
| CESAR1 C4-heat | Tong P_tot | Held out | 99/99 | 36.69 | -35.95 | C0: 26.68; A12 C5: 36.91 |
| CESAR1 C4-heat | Li P_CO₂ (in-range) | Held out | 58/58 | 36.36 | -15.15 | C0: 63.08; A12 C5: 54.71 |
| MDEA+PZ M0 | Kamps P_tot | Zero-fit pred. | 10/10 | 39.11 | -32.18 | M2 (fit): 41.23; A12 M0: 44.17 |
| MDEA+PZ M0 | Bishnoi P_CO₂ | Zero-fit pred. | 13/13 | 77.78 | -77.78 | M2 (fit): 24.52; A12 M0: 41.09 |
| MDEA+PZ M0 | Derks P_CO₂ | Zero-fit pred. | 84/100 | 17.97 | +0.33 | M2 (held out): 51.28; A12 M0: 77.90 |
| MEA+MDEA 3-pair | Austgen T.III P_CO₂ | Calibration | 16/16 | 24.15 | +8.40 | Transfer: 76.49 |
| DEA+MDEA zero-fit | Austgen T.IV P_CO₂ | Zero-fit pred. | 16/16 | 17.96 | -17.11 | — |
| MEA+AMP zero-fit | Choi T.3 9/21 wt% P_CO₂ | Zero-fit pred. | 22/22 | 27.47 | -21.60 | — |
| MEA+AMP zero-fit | Choi T.3 15/15 wt% P_CO₂ | Zero-fit pred. | 23/23 | 41.25 | -1.09 | — |
| MEA+AMP zero-fit | Choi T.3 21/9 wt% P_CO₂ (all) | Zero-fit pred. | 23/23 | 104.95 | +63.17 | — |
| MEA+AMP zero-fit | Choi T.3 21/9 wt% (omit 0.025 kPa) | Sensitivity | 22/22 | 25.14 | -18.54 | — |

ᵃ Kamps source row 8 reports a solid precipitate and is excluded from pressure scoring (94/95 scored); PZ Round 4 inherits 2 December stability cuts at the Kamps row 68 stock with 0 Kamps pressure residuals in the objective. Yi (2024) values are eNRTL correlation AARDs on fitted datasets; Derks MDEA+PZ has 84 measured rows among 100 listed states.

## Table 3 — Four-Solid Liquidus and Crystallization Summary

| Benchmark / Condition | Role | Coverage | Round 4 Result |
|---|---|---|---|
| Fosbøl T1 · PZ–H₂O (ice) | Prediction (fixed law) | 12 rows | Assigned MAE 0.16 K (bias -0.16 K); 12/12 phase matches |
| Fosbøl T1 · PZ–H₂O (3 PZ solids) | Solid-law refit | 36 rows | Assigned MAE 1.35 K (PZ·6H₂O), 1.78 K (PZ·½H₂O), 2.16 K (PZ); E1 4.38 wt% / -1.55 °C, peak 44.35 wt% / 41.69 °C, E2 61.63 wt% / 35.91 °C, P1 77.72 wt% / 68.79 °C |
| Fosbøl T2 · AMP–H₂O (ice) | Prediction (AMP Fit A) | 14 rows | Ice-onset MAE 0.89 K (bias +0.03 K); 14/14 matches |
| Fosbøl T3 · Unloaded CESAR1 | Coupled calibration | 24 rows | First-solid MAE 1.41 K (C4-heat, 16/24 matches) vs. 1.42 K (C5-dicarb) |
| Hilliard App. I.1 · Unloaded PZ DSC | Held-out prediction | 45 rows | Liquidus MAE 3.95 K, bias -2.81 K, 37/45 phase matches (5 °C/min DSC ramp) |
| Freeman Fig. 1 · Loaded 8 m & 10 m PZ | Held-out prediction | 16 lean + 4 rich | Lean MAE: 8 m 6.05 → 5.02 K (end err +13.44 K); 10 m 6.24 → 4.88 K (end err +13.22 K); 10 m descends monotonically; 4 rich limits undeclared (H⁺PZCOO⁻·H₂O) |
| 5 m PZ duty stock · 40 °C, 100 kPa | Absorber/lean screen | 4 endpoints | All 4 declared solids undersaturated; max log₁₀(Q/K) = -0.223 (ice, rich); closest PZ·6H₂O = -0.483 (lean from 130 °C) |
| CESAR1 C4-heat · Loaded 26.6/12.8 wt% | 100 kPa boundary | 17 loadings | PZ·6H₂O onset falls from 294.45 K (α=0) to 270.43 K (α=0.35); undersaturated in 263–333 K for α ≥ 0.40; misses Morlando rich precipitation (α > 0.60) |
| MDEA+PZ · 45/5 & 35/15 wt%, 100 kPa | Crystallization margin | 2 stocks × 2 arms | M0 max crossings: 45/5 29.33/21.06 °C; 35/15 36.07/34.21 °C. At 40 °C, α=0.25 (45/5): SI = -3.65 (M0) vs. -3.10 (M2); at 20 °C unloaded: +0.612 (M0) vs. -0.681 (M2) |

## Table 4 — Unified 11-Solvent Stripper Duty Ranking (110 / 120 / 130 °C)

Each duty cell lists `Q_des / Q_sens / Q_vap / Total` in GJ/t CO₂, ranked by 110 °C total.

| Solvent arm (unloaded wt%) | 110 °C | 120 °C | 130 °C | Duty TPD | Wider TPD |
|---|---:|---:|---:|---|---|
| AMP Fit A (30) | 1.569 / 0.676 / 0.321 / **2.565** | 1.578 / 0.632 / 0.269 / **2.480** | 1.567 / 0.603 / 0.234 / **2.404** | Clear 0/7 | Duty set only |
| MEA + MDEA 3-pair (15/35) | 1.610 / 0.708 / 0.279 / **2.596**† | 1.607 / 0.622 / 0.257 / **2.487**† | 1.588 / 0.565 / 0.247 / **2.399**† | Cond. 1/13 | 114/301 |
| DEA + MDEA zero-fit (15/35) | 1.588 / 0.800 / 0.299 / **2.686** | 1.585 / 0.751 / 0.250 / **2.586** | 1.552 / 0.720 / 0.218 / **2.490** | Clear 0/13 | 0/301 |
| CESAR1 C4-heat (26.6/12.8) | 1.861 / 0.434 / 0.455 / **2.750** | 1.898 / 0.394 / 0.357 / **2.649** | 1.899 / 0.371 / 0.284 / **2.555** | Clear 0/27 | 0/1,637 avail. (10 unavail. at 160 °C) |
| MEA + AMP zero-fit (15/15) | 1.659 / 0.750 / 0.357 / **2.766** | 1.683 / 0.656 / 0.306 / **2.646** | 1.690 / 0.592 / 0.271 / **2.553** | Clear 0/13 | 0/39 (3-stock duty); 0/943 census |
| MEA PAS′ (30) | 1.850 / 0.649 / 0.294 / **2.793** | 1.865 / 0.538 / 0.253 / **2.656** | 1.864 / 0.469 / 0.224 / **2.557** | Clear 0/7 | Duty set only |
| MEA P0 (30) | 1.804 / 0.675 / 0.345 / **2.823** | 1.824 / 0.551 / 0.301 / **2.677** | 1.830 / 0.475 / 0.270 / **2.574** | Clear 0/7 | Duty set only |
| PZ Round 4 (30.1) | 1.823 / 0.553 / 0.499 / **2.876** | 1.905 / 0.469 / 0.406 / **2.779** | 1.964 / 0.418 / 0.332 / **2.714** | Clear 0/7 | 5/3,893 |
| DEA Fit A (30) | 1.591 / 0.997 / 0.323 / **2.911** | 1.608 / 0.923 / 0.268 / **2.800** | 1.607 / 0.874 / 0.228 / **2.710** | Clear 0/7 | Duty set only |
| MDEA Fit A (50) | 1.499 / 1.102 / 0.357 / **2.958** | 1.468 / 1.066 / 0.303 / **2.837** | 1.390 / 1.044 / 0.268 / **2.702** | Clear 0/7 | Duty set only |
| MDEA + PZ M0 (45/5) | 1.599 / 1.088 / 0.354 / **3.041** | 1.638 / 0.991 / 0.305 / **2.934** | 1.643 / 0.918 / 0.274 / **2.835** | Clear 0/7 | 0/523 |
| CESAR1 C5-dicarb (26.6/12.8) [comp.] | 1.862 / 0.435 / 0.449 / **2.746** | 1.898 / 0.394 / 0.353 / **2.645** | 1.899 / 0.371 / 0.282 / **2.551** | Clear 0/27 | 0/1,637 avail. (10 unavail. at 160 °C) |
| MDEA + PZ M2 (45/5) [comp.] | 1.614 / 0.933 / 0.296 / **2.842** | 1.561 / 0.893 / 0.252 / **2.706** | 1.467 / 0.868 / 0.225 / **2.560** | Clear 0/7 | 26/523 |

† MEA+MDEA three-pair shares a 40 °C rich absorber parent with a shallow resolved TPD descent (-0.000353 RT); the full census finds 114/301 descents across 313.15–390.29 K and clears at 403.15 K. 130 °C values extrapolate donor organic reaction laws (e.g., 395 K upper bound for all 5 PZ organic reactions).
