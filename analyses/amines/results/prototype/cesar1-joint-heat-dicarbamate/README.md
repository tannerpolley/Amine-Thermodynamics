# CESAR1 joint pressure and differential heat calibration

Exploratory study for [issue 465](https://github.com/tannerpolley/Amine-Thermodynamics/issues/465). The shared Paper 1, AMP Fit A and fixed-shared PZ A12 parameters are common to every candidate. The earlier C4 pressure fit supplies the starting point. The fifth interaction was selected by the earlier pressure-only QR screen. Brúder, Morlando, Tong, Li and Hartono's other blends enter only after endpoint selection.

Neither joint fit recovered the 10–12% Hartono heat target. C5-dicarb gave the lowest Hartono heat error of the two (17.04%), while improving Hartono and Brúder partial pressures and unloaded SLE over C4. The improvement also reached independent speciation: PZ dicarbamate-group NMR MAE fell from 0.00546 to 0.00153 mole fraction. Morlando pressure and heat deteriorated to 19.69% and 21.26% from C4’s 15.23% and 18.25%. Both arms retained zero resolved descents and zero unresolved trials across 156 starts. All fitted coordinates settled inside their bounds.

At 120 °C C4-heat and C5-dicarb required 2.825 and 3.003 GJ/t CO₂, compared with 2.457 for C2a. The higher desorption and steam terms outweighed the sensible-heat savings from increased cyclic capacity. Across all six new duties, absorber and stripper pressure roots closed and all three duty terms were available. These are equilibrium screening results.

## Calibration

Each block contributes its mean squared residual to twice the least-squares cost. In order, the blocks are 43 Hartono Table 5 log CO₂ pressure ratios, 36 Hartono 2013 unloaded log total pressure ratios, 24 Fosbøl Table 3 observed-solid affinities (ln Q − ln K at the measured temperature), and 44 Hartono differential heat residuals (calculated/measured − 1). Each row is divided by the square root of its block size. The positive absorption heat in kJ/mol CO₂ is the centered, ±0.1 K Gibbs–Helmholtz difference of the equilibrium liquid CO₂ fugacity relative to pure CO₂ vapor at fixed bubble pressure and analytical loading, as in #458. All four weights were fixed at unity before fitting. No held-out data select a weight, start, coordinate or endpoint.

At the 333 K reference temperature each released interaction intercept is restricted to [−1,+1]. The AMPH⁺–HPZCOO interaction adds b(1/T−1/333 K), with b in [−300,+300] K. The smaller weighted sum of squares across the two starts selects each endpoint. Conditional standard errors use the free-coordinate Jacobian and pooled weighted residual variance with 147 minus the number of free coordinates as degrees of freedom. They describe local fit curvature under these weights. They omit uncertainty in the fixed solvent models, dependent rows and the chosen heat convention.

## Reproduction and row ledgers

From the repository root run `bash analyses/amines/results/prototype/cesar1-joint-heat-dicarbamate/run.sh` with the locked wheel present. The script limits concurrent processes to three. The wheel SHA-256 is `9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1` from Engine `38fba6d496b64f932c3235359f86fc4ffa7393cf`. The Paper 1 display check exited 0 (27 tables, 17 figures, 154 records).

Each arm's start JSON records bounds, coefficients, conditional standard errors, fit cost and replay maximum. Corresponding replay CSV files enumerate all 147 weighted residuals. The arm-prefixed loaded, unloaded, other_blends, bruder2011, morlando, nmr, morlando_extended, tong and li2013 CSV files retain the experimental and calculated values. The original Morlando ledger includes all 300 rows, including the high-temperature refusals under the original declaration. The extended ledger evaluates the same 44 pressure rows under the 423.15 K window, six unloaded and 38 loaded. The in-range score covers 236 loaded pressures and excludes the 20 in-range unloaded references. The 128 Morlando heats span three blend compositions. Table 8 NMR uses eight 298.15 K states with the inherited 1 bar liquid approximation to 1 atm. The Li file retains the 20 observations outside the 58-row comparison.

Each grid file retains all eight temperatures requested by the predecessor. The compressed liquid stability trials cover four temperatures and three loadings at max(1 bar, 1.05 × bubble pressure). The sle, solid_branches, root_checks and first_onsets files respectively record direct solves, four solid branches per composition, independent affinity checks and highest crossing on cooling. Loaded solid onsets use 26.7 wt% AMP and 12.9 wt% PZ. Only unloaded compositions have measured solid onsets. The search over 232–395 K includes ice, PZ, its hemihydrate and hexahydrate. Loaded onsets extrapolate the liquid chemistry and exclude carbonated solids.

The equilibrium duty screen uses 26.6 wt% AMP and 12.8 wt% PZ, a 40 °C absorber at 5 kPa CO₂, and stripper lean loading at 10 kPa CO₂. Desorption, equilibrium water vaporization and sensible duties use the same loading swing per kg unloaded stock and 10 K exchanger approach as [the C2a calculation](../epcsaft-high-t-caloric-reaction-unlock/README.md). The 500 K water ideal-gas heat-capacity extension, neutral AMP and PZ gas heat capacities and 423.15 K reaction windows are inherited. High-temperature pressure and duty results extrapolate beyond the organic reaction data.

Published e-NRTL scores, dataset roles, exact available counts and table locators are retained in the [source comparison](../cesar1-epcsaft-vs-enrtl/enrtl.csv). Hartono and Morlando sometimes report wider temperature or mixture coverage. Yi's 7.3% Hartono heat prediction is approximate and its scoring count is unstated.

[All numerical scores](summary.json) · [Heat and pressure comparison](figures/fig1_cesar1_heat_pressure_pareto.pdf) · [Isotherms and differential heats](figures/fig2_cesar1_isotherms_and_heats.pdf)

| Records | C4-heat | C5-dicarb |
|---|---|---|
| Endpoints and starts | [selected](C4-heat.json) · [start0](C4-heat_start0.json) · [start1](C4-heat_start1.json) · [start0 replay](C4-heat_start0_replay.csv) · [start1 replay](C4-heat_start1_replay.csv) | [selected](C5-dicarb.json) · [start0](C5-dicarb_start0.json) · [start1](C5-dicarb_start1.json) · [start0 replay](C5-dicarb_start0_replay.csv) · [start1 replay](C5-dicarb_start1_replay.csv) |
| Calibration and other Hartono observations | [loaded](C4-heat_loaded.csv) · [unloaded](C4-heat_unloaded.csv) · [other blends](C4-heat_other_blends.csv) | [loaded](C5-dicarb_loaded.csv) · [unloaded](C5-dicarb_unloaded.csv) · [other blends](C5-dicarb_other_blends.csv) |
| Independent campaigns | [bruder2011](C4-heat_bruder2011.csv) · [tong](C4-heat_tong.csv) · [li2013](C4-heat_li2013.csv) · [morlando](C4-heat_morlando.csv) · [morlando extended](C4-heat_morlando_extended.csv) · [nmr](C4-heat_nmr.csv) | [bruder2011](C5-dicarb_bruder2011.csv) · [tong](C5-dicarb_tong.csv) · [li2013](C5-dicarb_li2013.csv) · [morlando](C5-dicarb_morlando.csv) · [morlando extended](C5-dicarb_morlando_extended.csv) · [nmr](C5-dicarb_nmr.csv) |
| Grid and phase stability | [grid](C4-heat_grid.csv) · [stability](C4-heat_stability.csv) | [grid](C5-dicarb_grid.csv) · [stability](C5-dicarb_stability.csv) |
| Unloaded and loaded solid onsets | [sle](C4-heat_sle.csv) · [solid branches](C4-heat_solid_branches.csv) · [root checks](C4-heat_root_checks.csv) · [first onsets](C4-heat_first_onsets.csv) | [sle](C5-dicarb_sle.csv) · [solid branches](C5-dicarb_solid_branches.csv) · [root checks](C5-dicarb_root_checks.csv) · [first onsets](C5-dicarb_first_onsets.csv) |
| Duty and endpoint checks | [duty](C4-heat_duty.csv) · [duty states](C4-heat_duty_states.csv) · [duty caloric](C4-heat_duty_caloric.csv) · [duty tpd](C4-heat_duty_tpd.json) | [duty](C5-dicarb_duty.csv) · [duty states](C5-dicarb_duty_states.csv) · [duty caloric](C5-dicarb_duty_caloric.csv) · [duty tpd](C5-dicarb_duty_tpd.json) |

## Campaign comparisons

AARD (%) unless indicated. C0 transfers single-solvent parameters. C2 fits unloaded VLE and SLE plus 30 of the 43 Hartono partial pressures. C3 and C4 fit all three pressure/SLE blocks. The two joint arms also fit the 44 CESAR1 heats. All remaining observations are outside these arms’ objectives. H, Y and M denote published e-NRTL models from Hartono, Yi and Morlando.

| Measurement | Rows | C0 | C2 | C3 | C4 | C4-heat | C5-dicarb | Published e-NRTL (AARD %, role and count) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Hartono CESAR1 partial P | 43 | 133.09 | 131.19 | 32.87 | 32.02 | 34.83 | 25.04 | H 11.5 (43), Y 20.1 (43), M 14.6 (43), all fitted |
| Brúder partial P | 49 | 124.97 | 123.34 | 46.58 | 44.62 | 48.90 | 42.13 | H 23.7 (n unstated), Y 29.4 (49), M 25.0 (49), all fitted |
| Morlando loaded total P through 130 °C | 236 | 13.99 | 14.47 | 16.80 | 15.23 | 18.62 | 19.69 | M 7.0 (274 fitted through 150 °C) |
| Hartono CESAR1 heat | 44 | 10.07 | 10.19 | 21.05 | 23.53 | 18.90 | 17.04 | Y ≈7.3 (predicted, n unstated) |
| Morlando heat | 128 | 19.62 | 19.77 | 19.07 | 18.25 | 22.08 | 21.26 | M 10.2 (129 fitted) |
| Hartono unloaded total P | 36 | 2.11 | 2.10 | 1.16 | 1.16 | 1.18 | 1.15 | — |
| Hartono CESAR1 total P | 79 | 19.55 | 20.15 | 24.40 | 21.38 | 28.10 | 29.80 | — |
| Hartono total P across blends | 276 | 24.46 | 24.58 | 26.60 | 25.28 | 28.10 | 31.63 | H 10.2 (n unstated), Y 20.4 (276), both fitted |
| Other Hartono blends, total P | 197 | 26.44 | 26.36 | 27.48 | 26.84 | 28.10 | 32.36 | — |
| Other Hartono blends, heat | 41 | 8.65 | 8.76 | 11.76 | 14.33 | 13.12 | 9.35 | — |
| Tong total P | 99 | 16.09 | 16.22 | 35.66 | 34.69 | 36.42 | 36.91 | H 24.4 (n unstated), Y 23.7 (99), both fitted |
| Li partial P through 130 °C | 58 | 71.34 | 71.61 | 54.52 | 48.90 | 62.48 | 54.71 | Y 14.9 (83 fitted), M 17.4 (78 fitted) |
| Fosbøl first-solid MAE (K) | 24 | 6.68 | 6.60 | 1.80 | 1.82 | 2.06 | 1.60 | — |
| Morlando 140–150 °C incl. bases | 44 | 8.37 | 8.42 | 13.83 | 14.62 | 12.35 | 15.02 | — |

## Endpoints and replay

| Coordinate | C4-heat | C5-dicarb |
| --- | --- | --- |
| AMP–PZ | -0.1605152 (SE 0.012752) | -0.179066 (SE 0.011102) |
| AMPH⁺–HPZCOO | -0.5388414 (SE 0.026962) | -0.6390978 (SE 0.026018) |
| AMP–PZCOO⁻ | -0.2794802 (SE 0.028624) | -0.3046339 (SE 0.037337) |
| AMP–HPZCOO | -0.2208468 (SE 0.0089307) | -0.1303488 (SE 0.01401) |
| AMPH⁺–HPZCOO slope (K) | 221.3984 (SE 61.028) | 192.8816 (SE 48.152) |
| AMP–PZ(COO)₂²⁻ | fixed at zero | -0.6874389 (SE 0.042532) |

C4-heat start costs were 0.12128325409 and 0.12128325396. Fresh evaluation changed the 147 weighted residuals by at most 0.

C5-dicarb start costs were 0.08619693251 and 0.08619692552. Fresh evaluation changed the 147 weighted residuals by at most 0.

## Fluid stability, solids and speciation

The inherited root search used its warm-start recovery once for C4-heat and twice for C5-dicarb. All three re-evaluations solved the original state. The initial residuals and retried states are in the [C4-heat](C4-heat_solid_retries.csv) and [C5-dicarb](C5-dicarb_solid_retries.csv) ledgers.

C4-heat completed 12 parent searches and 156 trials with 0 resolved descents. The maximum absolute affinity residual over 74 roots was 5.47e-13. The first-solid assignment matched 15/24 unloaded observations. The loaded first onsets span 22.82 °C at zero loading to -25.63 °C at 0.65. First solids by increasing loading: PZ·6H2O from 0.00, ice from 0.40.

C5-dicarb completed 12 parent searches and 156 trials with 0 resolved descents. The maximum absolute affinity residual over 74 roots was 5.76e-13. The first-solid assignment matched 16/24 unloaded observations. The loaded first onsets span 21.88 °C at zero loading to -21.61 °C at 0.65. First solids by increasing loading: PZ·6H2O from 0.00, ice from 0.50.

| NMR group MAE, mole fraction (8 states) | C0 | C2 | C3 | C4 | C4-heat | C5-dicarb |
| --- | --- | --- | --- | --- | --- | --- |
| AMP_total_free | 0.00752 | 0.00752 | 0.00747 | 0.00747 | 0.00747 | 0.00746 |
| AMP_carb | 0.00037 | 0.00038 | 0.00046 | 0.00046 | 0.00046 | 0.00049 |
| PZ_total_free | 0.00176 | 0.00181 | 0.00563 | 0.00563 | 0.00558 | 0.00311 |
| PZ_monocarb | 0.00145 | 0.00064 | 0.00834 | 0.00836 | 0.00815 | 0.00225 |
| PZ_dicarb | 0.00096 | 0.00112 | 0.00545 | 0.00546 | 0.00530 | 0.00153 |
| inorganic | 0.00066 | 0.00081 | 0.00270 | 0.00271 | 0.00258 | 0.00240 |

## Equilibrium minimum duty

| Arm | Stripper (°C) | Swing (mol/kg stock) | Desorption (GJ/t) | Steam (GJ/t) | Sensible (GJ/t) | Total (GJ/t CO₂) |
| --- | --- | --- | --- | --- | --- | --- |
| C2a | 110 | 1.922 | 1.724 | 0.286 | 0.525 | 2.534 |
| C2a | 120 | 2.094 | 1.736 | 0.240 | 0.482 | 2.457 |
| C2a | 130 | 2.214 | 1.721 | 0.206 | 0.456 | 2.382 |
| C4-heat | 110 | 2.413 | 1.942 | 0.561 | 0.387 | 2.890 |
| C4-heat | 120 | 2.592 | 2.012 | 0.447 | 0.366 | 2.825 |
| C4-heat | 130 | 2.701 | 2.049 | 0.350 | 0.355 | 2.754 |
| C5-dicarb | 110 | 2.230 | 2.005 | 0.697 | 0.417 | 3.118 |
| C5-dicarb | 120 | 2.426 | 2.068 | 0.548 | 0.386 | 3.003 |
| C5-dicarb | 130 | 2.549 | 2.095 | 0.416 | 0.370 | 2.881 |

All 60 C4-heat and 61 C5-dicarb duty-screen bubbles met the 1e-10 residual tolerance (maxima 1.12e-12 and 1.08e-12, respectively). The seven compressed absorber and stripper endpoint parents per arm had zero resolved descents and zero unresolved trials.
