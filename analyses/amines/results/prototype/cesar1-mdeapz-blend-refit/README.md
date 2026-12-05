# CESAR1 blend-interaction refit

Exploratory extension of [the frozen AMP + PZ benchmark](../cesar1-epcsaft-vs-enrtl/README.md) for [issue 462](https://github.com/tannerpolley/Amine-Thermodynamics/issues/462). The Paper 1 parameters, AMP Fit A, fixed-shared PZ A12, 15-species chemistry and Fosbøl dissolution constants are inherited. The Engine wheel is epcsaft 0.1.2, commit 38fba6d496b64f932c3235359f86fc4ffa7393cf, verified archive SHA-256 9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1.


**The standard-bounded refit closes most of the Hartono pressure gap. The published e-NRTL pressure scores describe fits to the respective campaigns.** C4 reduces Hartono partial-pressure AARD to 32.02% and independent Brúder AARD to 44.62%. The corresponding C2 errors were 131.19% and 123.34%. C4 gives 15.23% on the 236 in-range Morlando total pressures held out through 130 °C. Morlando reports 7.0% on 274 fitted pressures through 150 °C. The reciprocal-temperature slope improves both external pressure scores relative to C3, but increases the Hartono heat error. No generic Engine deficiency emerged.

| Property and dataset | C0 | C2 | C3 | C4 | Published e-NRTL |
|---|---:|---:|---:|---:|---|
| Hartono partial P, 43 (C3/C4 fitted) | 133.1 | 131.2 | 32.87 | 32.02 | Hartono 11.5, Yi 20.1, Morlando 14.6 (fitted) |
| Brúder partial P, 49 held out | 125.0 | 123.3 | 46.58 | 44.62 | Yi 29.4, Morlando 25.0 (fitted) |
| Morlando total P, 236 held out | 14.0 | 14.5 | 16.80 | 15.23 | Morlando 7.0 (274 fitted through 150 °C) |
| Tong total P, 99 held out | 16.1 | 16.2 | 35.66 | 34.69 | Yi 23.7 (fitted) |
| Li partial P, 58 in range | 71.3 | 71.6 | 54.52 | 48.90 | Different coverage, Yi 14.9 (83), Morlando 17.4 (78) |
| Hartono heat, 44 | 10.1 | 10.2 | 21.05 | 23.53 | Yi prediction approximately 7.3, scoring count unstated |
| Morlando heat, 128 held out | 19.6 | 19.8 | 19.07 | 18.25 | Morlando 10.2 (129 reported fit points) |
| Fosbøl unloaded SLE, 24 (MAE in K) | 6.68 | 6.60 | 1.80 | 1.82 | No published counterpart |

All scores except SLE are AARD (%). Observed unloaded solids are assigned correctly at 16/24 compositions in each refit. The two starts reproduce the same objective within 10⁻⁹ for C3 (difference 6.5 × 10⁻¹⁰) and within 10⁻¹² for C4. Replaying each endpoint gives zero maximum change in its 103 weighted residuals. C3 leaves a temperature-related pressure bias within Hartono's campaign. The geometric mean predicted/measured total-pressure ratios at 40 and 120 °C are 0.56 and 0.93. This motivated C4 without using external observations to select slope terms.

| Coordinate | C3 estimate (SE) | C4 estimate (conditional SE) |
|---|---:|---:|
| AMP–PZ | −0.17079 (0.01256) | −0.17013 (0.01243) |
| AMPH⁺–HPZCOO | −0.53400 (0.02410) | −0.51397 (0.02380) |
| AMP–PZCOO⁻ | −0.30387 (0.02800) | −0.30036 (0.02781) |
| AMP–HPZCOO | −0.23036 (0.00863) | −0.23298 (0.00849) |
| AMPH⁺–HPZCOO reciprocal-temperature slope (K) | fixed at zero | −150 (active lower bound) |

Constants have bounds [−1, +1]. The native slope law adds b[1/T − 1/(333 K)] to the reference value, with T in kelvin and a prototype slope range ±150 K. At its fitted bound the effective interaction ranges from −0.575 to −0.436 over 293.15–403.15 K. All four intercepts remain interior. The fit gives no two-sided slope uncertainty. The PZ monocarbamate-group NMR MAE deteriorates from 0.00064 mole fraction in C2 to 0.00834 and 0.00836 in C3 and C4.

Both refits completed 12/12 compressed-fluid TPD searches and all 156/156 trial starts with zero resolved descents and zero unresolved trials. At 80 °C and loading 0.65 the C2 minimum of −0.00228 RT becomes zero to numerical precision in both arms. These finite searches cannot establish global stability. Among the four candidate solids, the loaded first onset switches from PZ hexahydrate at loading 0.30 to ice at 0.35 in both refits. The C3 onset runs from 22.30 °C unloaded to −21.04 °C at 0.65, and C4 runs from 22.34 to −18.81 °C. The measurements constrain only the unloaded SLE. The loaded curves extrapolate the liquid chemistry and omit carbonated solids.

C3's broad first-onset bracket encountered liquid residuals 0.0134 and 0.571 at loadings 0.45 and 0.55. Individual solid brackets recover ice roots at 255.204 and 253.398 K with competing affinities below zero. One C4 cold start at 289.529 K and loading 0.45 stalled at residual 0.0500. Initializing from the liquid 0.05 K warmer solved the original state at residual 8.9 × 10⁻¹⁴. Across all 38 first onsets in each arm, the largest absolute saturation residual is below 6 × 10⁻¹³ in ln Q − ln K. All raw failed calls remain recorded.

**Conditional C5 endpoint test.** Holding C4's blend coefficients fixed and fitting HPZCOO–water and PZCOO⁻–water to the same 43 Hartono pressures moves them from 0 and 0.07407 to 0.00010 and 0.07583. Both species require carbon, so these releases leave the unloaded blocks invariant. Hartono, Brúder and Morlando pressure AARDs become 32.00%, 44.31% and 15.15%. This targeted test finds little improvement from the two largest PZ water sensitivities. It does not distinguish the broader limits of A12, AMP chemistry and alternative blend interaction forms. These results support no upstream Engine change and no Paper 1 parameter adoption. [Diagnostic endpoint](C5.json)

## Why the two-coordinate calibration missed the pressure

C0 overpredicts the geometric mean partial pressure by factors of 2.87, 2.09 and 1.65 at 313, 333 and 353 K. Perturbing each coordinate separately on all 43 Hartono Table 5 observations gives the following largest absolute shifts from C0 at either full bound. These are extremes over states and signs, not typical shifts.

| Interaction | Maximum absolute change in log₁₀ partial pressure |
|---|---:|
| AMP–HPZCOO | 7.51 |
| AMP–PZ | 6.71 |
| AMP–PZCOO⁻ | 3.30 |
| AMPH⁺–HPZCOO | 1.99 |
| AMP–PZ(COO)₂²⁻ | 1.63 |
| AMPH⁺–PZ(COO)₂²⁻ | 0.91 |
| AMPH⁺–PZCOO⁻ (C2 ion coordinate) | 0.47 |
| PZ–AMPCOO⁻ | 0.014 |
| PZH⁺–AMPCOO⁻ | 0.00075 |

HPZCOO denotes the net-neutral, protonated PZ monocarbamate zwitterion. The pressure Jacobian uses centered ±0.01 increments in each dimensionless interaction, or fractional increments for permittivity parameters. Pivoted QR selected AMP–PZ, AMPH⁺–HPZCOO, AMP–PZCOO⁻ and AMP–HPZCOO in that order. AMP–PZ(COO)₂²⁻ has a larger individual RMS log-pressure derivative than AMP–HPZCOO (1.18 versus 1.09), but contributes less independent variation after the earlier directions are accounted for. It ranks fifth, with an absolute QR diagonal of 1.53, between 3.22 for fourth-ranked AMP–HPZCOO and 0.60 for sixth-ranked AMPH⁺–PZ(COO)₂²⁻. The eleven blend-only singular values span 33.16 to 0.000192. The last two pivots involve AMPCOO⁻. An unconstrained local projection onto the first four directions reduces the RMS log-pressure residual from 0.861 to 0.162. That linear calculation motivates the nonlinear fit.

At equal absolute increments, AMP–water (RMS derivative of ln p = 18.99), HPZCOO–water (8.37) and PZCOO⁻–water (5.09) have greater local pressure leverage than either of the original blend coordinates. Their strength alone cannot assign error to a single-amine endpoint. PZH⁺–bicarbonate and PZH₂²⁺–bicarbonate give 0.0236 and 0.000319. Both have inherited A12 coefficients and stay fixed during calibration. For fractional changes in PZ and HPZCOO dielectric volume and temperature the derivatives range from 0.020 to 0.077. Shared ionic-region permittivity gives 1.08 per fractional change.

[Every OAT state](screen.csv) · [Screen summary](sensitivity.csv) · [QR and singular values](directions.json) · [All-coordinate Jacobian diagnostics](pressure_diagnosis.json) · [Shared permittivity states](ionic_permittivity.csv)

## Estimation and data roles

The objective is half the sum of three block mean squared residuals. The blocks contain 43 Hartono 2021 Table 5 log partial-pressure ratios, 36 Hartono 2013 unloaded log total-pressure ratios and 24 Fosbøl Table 3 affinities of the **observed solid at the measured temperature**. The latter includes the printed +0.25 °C ice point. No heat, loaded total pressure, external campaign or NMR measurement enters the optimizer or parameter ranking. C2 previously used only 30 of the 43 partial pressures. Conditional SEs use the free-column local Jacobian, weighted residual sum of squares and residual degrees of freedom. These SEs depend on the chosen block weights.

The pressure basis is kPa. Loading is mol CO₂ per mol AMP + PZ, with Li's printed alkalinity basis converted as in the prior benchmark. Source tables, measurement bases, applicability windows and PDF hashes are in the [source manifest](../cesar1-epcsaft-vs-enrtl/sources.csv). The [published e-NRTL scores](../cesar1-epcsaft-vs-enrtl/enrtl.csv) give fit roles and exact panel comparability. The 12 Morlando triangles in Figure 1 use loaded total pressure minus unloaded total pressure as a proxy for CO₂ partial pressure. Its scored total pressures and heats cover three blends. Heat uses the isobaric Gibbs–Helmholtz derivative with the temperature-dependent mixture reevaluated at both derivative temperatures.

## Replay and retained observations

From this directory use the repository's locked Python, set OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1 and AGENT_HEAVY_CORES=3, and invoke heavy jobs through agent-heavy and timeout (one hour per stage). Run study.py and diagnostics.py for the sensitivity screen. Run fit.py with C3, then C4, as its argument. Run predict.py for each arm with grid, pressures and morlando, followed by solids after grid. Run onsets.py for each arm to verify individual saturation roots, then score.py and render.py. The published C0/C2 data and comparator scores are read directly from the neighboring benchmark. A maximum of three processes performed calculations concurrently.

The two fit starts per arm and a fresh residual-vector replay are in C3_start0.json, C3_start1.json, C4_start0.json and C4_start1.json. C3.json and C4.json supply the lowest-cost endpoints. The CSV prefixes C3_ and C4_ identify modeled values. The suffixes loaded and unloaded contain Hartono CESAR1 results, other_blends the remaining Hartono observations, bruder2011 and li2013 the partial pressures, tong the total pressures, morlando the total pressures and calorimetry, and nmr the six measured species groups at eight states. Each grid file retains every requested bubble, including the 26 requests beyond 403.15 K. The 20 Li and 44 Morlando out-of-domain rows remain visible. The 130 °C cases extrapolate beyond the AMP candidate temperature range. The finite stability files contain trial-level compositions and TPD. The sle files retain the direct onset calculation including unsuccessful attempts, solid_branches contains all four candidates at 38 compositions, root_checks contains independent affinity evaluations, and first_onsets ranks the bracketed roots on cooling.

[Pressure sensitivity and isotherms (PDF)](figures/fig1_cesar1_sensitivity_and_isotherms.pdf) · [Pressure, heat and SLE comparisons (PDF)](figures/fig2_cesar1_tweak_vs_enrtl.pdf) · [Numerical summary](summary.json)

For the conditional endpoint diagnostic, run bottleneck.py after C4. The Paper 1 display check exited 0 against the designated Publications checkout (27 tables, 17 figures, 154 records). Both requested figures were visually checked from their PNG exports, with vector PDF companions.
