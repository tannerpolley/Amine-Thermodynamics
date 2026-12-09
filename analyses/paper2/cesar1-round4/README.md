# CESAR1 cascade on the round-4 PZ foundation

This study evaluates joint pressure and heat calibration, transfer to whole experimental campaigns, the four-solid liquidus, and a cyclic duty screen for 26.6 wt% AMP / 12.8 wt% PZ. Loading is mol CO₂ per total analytical mol AMP + PZ. The results support decisions about the Paper 2 thermodynamics packet and await independent review. [Paper 2 program](https://github.com/tannerpolley/Amine-Thermodynamics/issues/454) · [Predecessor A12 study](../../amines/results/prototype/cesar1-joint-heat-dicarbamate/README.md)

## Results and model choice

C4-heat is the preferred CESAR1 candidate for the round-4 Paper 2 packet. C5-dicarb reduces the joint objective by 0.058% and estimates an AMP–PZ dicarbamate cross coefficient of 0.022 with a conditional standard error of 0.114. The extra coordinate changes the fitted pressures and heats only slightly. C0 gives the lowest Morlando total-pressure AARD in this comparison, while the joint fits give lower Morlando heat AARD and transfer substantially better to Brúder partial pressure.

The pressure and heat entries are AARD in percent. P means CO₂ partial pressure when marked partial. Fosbøl entries show first-solid onset MAE, signed calculated-minus-observed bias and RMSE in K.

| Observable (number of rows) | Round 4 C0 | Round 4 C4-heat | Round 4 C5-dicarb | A12 C4-heat | A12 C5-dicarb |
| --- | ---: | ---: | ---: | ---: | ---: |
| Hartono partial P (43) | 109.78 | 23.53 | 23.67 | 34.83 | 25.04 |
| Hartono CESAR1 total P (79) | 14.83 | 24.55 | 24.35 | 28.10 | 29.80 |
| Hartono unloaded total P (36) | 2.12 | 1.14 | 1.14 | 1.18 | 1.15 |
| Hartono heat (44) | 18.46 | 13.99 | 13.89 | 18.90 | 17.04 |
| Brúder partial P (49) | 74.32 | 36.86 | 36.83 | 48.90 | 42.13 |
| Morlando total P (236) | 12.89 | 16.66 | 16.55 | 18.62 | 19.69 |
| Morlando heat (128) | 28.13 | 18.58 | 18.51 | 22.08 | 21.26 |
| Tong total P (99) | 26.68 | 36.69 | 36.57 | 36.42 | 36.91 |
| Li partial P (58) | 63.08 | 36.36 | 36.32 | 62.48 | 54.71 |
| Fosbøl Table 3 (24) | 6.69 / 6.45 / 8.41 | 1.41 / 0.91 / 2.20 | 1.42 / 0.92 / 2.21 | 2.06 / 1.62 / 2.95 | 1.60 / 1.13 / 2.42 |

Yi 2024 Table 5 gives fitted AARD of 20.1% for Hartono partial P, 29.4% for Brúder, and 23.7% for Tong on the same campaign counts. Yi gives 14.9% on 83 Li points and approximately 7.3% for the Hartono heat comparison in Fig. 7(a), with scoring count unstated. Morlando's Table 5 gives fitted 7.0% total pressure (274 points) and 10.2% heat (129 points). Hartono Table 24 reports 11.5% for its own fitted 43 partial pressures. The published benchmark ledger identifies matching cohort sizes and data roles. [Benchmark ledger](../../amines/results/prototype/cesar1-epcsaft-vs-enrtl/enrtl.csv) [Yi et al., Table 5 and Fig. 7](https://doi.org/10.1016/j.seppur.2024.127924) · [Morlando et al., Table 5](https://doi.org/10.1021/acs.energyfuels.5c03281) · [Hartono et al., Table 24](https://doi.org/10.1016/j.fluid.2021.113235)

The TPD counts below are parent states with resolved descent, available parents and requested parents. For each arm the five Li rows at 160 °C account for ten unavailable relative-pressure searches. The A12 study sampled 12 grid parents and seven original duty parents per joint arm, with zero descents in 156 and 91 trials respectively.

| Parent cohort | C0 | C4-heat | C5-dicarb |
| --- | ---: | ---: | ---: |
| Grid | 0 / 256 / 256 | 0 / 256 / 256 | 0 / 256 / 256 |
| Experiment | 0 / 1322 / 1332 | 0 / 1322 / 1332 | 0 / 1322 / 1332 |
| Fixed experiment | 0 / 32 / 32 | 0 / 32 / 32 | 0 / 32 / 32 |
| Duty | 0 / 27 / 27 | 0 / 27 / 27 | 0 / 27 / 27 |

The four-solid loaded boundary is a fall in the PZ hexahydrate liquidus as CO₂ loading increases. The following limits describe the sampled 263–333 K interval.

| Arm | Onset at zero loading (K) | Last sampled loading with a crossing | Crossing (K) |
| --- | ---: | ---: | ---: |
| C0 | 303.90 | 0.30 | 270.61 |
| C4-heat | 294.45 | 0.35 | 270.43 |
| C5-dicarb | 294.48 | 0.35 | 269.63 |

All sampled points at and above loading 0.60 are undersaturated for the four declared solids. At the 298 K scan temperature, the most positive of the four affinities remains negative throughout 0.60–0.80 in all three arms. This misses Morlando’s qualitative rich-side precipitation onset with the declared solid basis.

Stripper terms are desorption, sensible heat, vaporization and total in GJ/t CO₂.

| Arm | 110 °C | 120 °C | 130 °C |
| --- | ---: | ---: | ---: |
| C0 | 1.699 / 0.626 / 0.505 / 2.830 | 1.781 / 0.553 / 0.418 / 2.752 | 1.836 / 0.505 / 0.348 / 2.688 |
| C4-heat | 1.861 / 0.434 / 0.455 / 2.750 | 1.898 / 0.394 / 0.357 / 2.649 | 1.899 / 0.371 / 0.284 / 2.555 |
| C5-dicarb | 1.862 / 0.435 / 0.449 / 2.746 | 1.898 / 0.394 / 0.353 / 2.645 | 1.899 / 0.371 / 0.282 / 2.551 |
| A12 C4-heat | 1.942 / 0.387 / 0.561 / 2.890 | 2.012 / 0.366 / 0.447 / 2.825 | 2.049 / 0.355 / 0.350 / 2.754 |
| A12 C5-dicarb | 2.005 / 0.417 / 0.697 / 3.118 | 2.068 / 0.386 / 0.548 / 3.003 | 2.095 / 0.370 / 0.416 / 2.881 |

The packet retains the six NMR-group errors, fitted coordinates, covariance matrices, observation and trial ledgers, summed duties, and replay checks. [Round-4 packet](packet_cesar1_round4.json)

## Model and calibration

The blend uses frozen Paper 1 AMP Fit A and the [11-coordinate primary PZ round 4](../../pz/results/reported/extension-4/fit.json.gz) on the qualified ePC-SAFT 0.1.2 wheel. The PZ point ties the Born diameters to the corresponding segment diameters in the paired ion families. HPZCOO is liquid-only. The vapor support is water, CO₂, AMP and PZ. Round 4 continues the December fit that introduced two cuts at the Kamps row 68 stock. The PZ calibration objective contains zero Kamps pressure residuals. [Stage 1 lineage](../../pz/README.md)

C0 sets the unlike-amine dispersion interaction coefficients to zero. C4-heat frees the four leading #462 cross pairs (AMP–PZ, AMPH⁺–HPZCOO, AMP–PZCOO⁻ and AMP–HPZCOO) and the reciprocal-temperature slope on AMPH⁺–HPZCOO. C5-dicarb adds AMP–PZ(COO)₂²⁻. The slope enters as \(b(1/T-1/333\ \mathrm{K})\). The intercept bounds are [−1, +1] and the slope bounds are [−300, +300] K. Each calibrated arm starts at the #462 C4 point and at the independent perturbation used in #465. The C4 starts use the predecessor's differenced optimizer Jacobian. Both C5 starts use native solved-state derivatives with the same objective, bounds and optimizer stopping rules.

The joint least-squares objective gives equal aggregate weight to four blocks. It uses log calculated-to-observed pressure ratios for 43 Hartono 2021 CO₂ partial pressures and 36 Hartono 2013 unloaded blend total pressures, assigned-solid natural-log affinity at 24 Fosbøl Table 3 temperatures, and calculated-to-observed heat minus one for 44 Hartono heats. The heat uses #465's 0.1 K isobaric temperature stencil centred at each bubble state. The absorber stock for Hartono and Brúder uses the existing 5 m AMP / 2.5 m PZ convention. The synthetic screen and duty use the specified mass fractions. [Pivot order](../../amines/results/prototype/cesar1-mdeapz-blend-refit/directions.json) · [Source tables and receipts](../../amines/results/prototype/cesar1-epcsaft-vs-enrtl/sources.csv)

Brúder partial pressure, Morlando total pressure, heat and NMR, Tong total pressure, and Li partial pressure remain held out from both blend objectives. AARD is the mean absolute relative deviation. Morlando and Li scores use the same 236 loaded and 58 in-range states through 130 °C as #465. Zero-loading Morlando references and the 140–150 °C continuation remain in the ledger. The five 160 °C Li rows remain outside the 423.15 K declaration. The C0 boundary replay recovered eight Li points at 20 °C using the #465 lower-temperature continuation and three unloaded Morlando references at 150 °C using the #464 upper limit. The retained replay records the first refusal and corrected closure. [Window replay](C0_window_replay.csv)

NMR compares the six Table 8 mole-fraction groups at the eight measured NMR loadings and 298.15 K, with the predecessor's 1 bar speciation convention. [Morlando data, §§3.2 and 3.4 and Tables 3–5, 8](https://doi.org/10.1016/j.ccst.2025.100458)

Conditional standard errors use the exact native parameter Jacobian of the 147 weighted residuals, conditional on the frozen single-amine fits, assigned phase basis and any active bounds. For the heat block the derivative includes the parameter dependence of the bubble pressure at which the two fixed-pressure activities are evaluated. The covariance uses residual variance with \(147-n_\mathrm{free}\) degrees of freedom. It quantifies local curvature within this model and objective.

## Fluid and solid phase calculations

The TPD grid uses eight equally spaced temperatures from 313.15 to 403.15 K, loadings 0.05–0.80 at 0.05 intervals, and each of 1.05 and 3.0 times the calculated bubble pressure. The experimental fluid searches use both factors and reuse exact duplicate thermodynamic states across observations. The property ledgers retain their state index. The Fosbøl and NMR trials use atmospheric experimental pressure. Duty endpoints include the original #464 pressure and both bubble factors. The lean caloric liquid at common reboiler pressure and exchanger midpoint use their caloric-state pressures.

Every parent has a status and a trial count. Completed searches give finite evidence for the admitted trial set. Resolved negative witnesses retain \(D/RT\), packing fraction and trial composition. Density side uses the native classification when supplied and the #461 packing fraction cutoff of 0.1 otherwise. Endpoint duties remain conditional on the phase screens. The survey uses a finite native trial set, so absence of detected descent is a sampled result.

The fixed ice law uses the predecessor 273.15 K anchor and IAPWS-06 constant-fusion-enthalpy approximation. Aqueous round-4 PZ activities refit \(a+b/T\) independently for 24 PZ·6H₂O, seven PZ·½H₂O and five anhydrous PZ observations in Fosbøl Table 1. All CESAR1 saturation calculations use those same four laws. Table 3 reports the first solid on cooling over the predecessor window, including the printed +0.25 °C ice entry flagged by the transcription. The loaded boundary uses the standard stock at 1 bar with all CO₂ in the liquid, 17 loadings from 0.0 to 0.80, and a 263–333 K scan. Bracketed branch crossings are resolved to saturation. Cold calculations extrapolate the frozen aqueous reaction correlations at their source coefficients. [Table 1 fit](fosbol_table1_fit.csv) · [Solid laws](solid_laws.json) · [Fosbøl et al., Tables 1 and 3 and §3](https://doi.org/10.1021/je200959m)

Morlando reports solids that prevented sampling concentrated CESAR1 above approximately 0.60 mol CO₂/mol total amine at room temperature. The four listed solids omit CO₂-bearing precipitates, including protonated PZ carbamate monohydrate (H⁺PZCOO⁻·H₂O). The observations give qualitative context for the rich side. [Morlando et al., §§2.6 and 3.4](https://doi.org/10.1016/j.ccst.2025.100458) · [Freeman et al., Fig. 1](https://doi.org/10.1016/j.ijggc.2009.10.008)

## Duty basis

The #464 protocol uses a 40 °C absorber at 5 kPa CO₂, a stripper lean bubble at 10 kPa CO₂ at each of 110, 120 and 130 °C, the absorber-rich liquid at the stripper temperature for the top vapor ratio, a 10 K cross-exchanger approach, and one kg of unloaded solvent. Desorption uses the rich-to-lean liquid enthalpy change and vapor CO₂ enthalpy at common pressure. Sensible heat uses equilibrium Cp at the exchanger midpoint. Water vaporization uses the top vapor water-to-CO₂ ratio and saturation enthalpy of vaporization. The water ideal-gas Cp extends to 500 K and AMP and PZ use Joback estimates. The 423.15 K reaction declaration retains the original coefficients. At 130 °C the organic laws are evaluated beyond their donor validity intervals. The results describe a specified equilibrium cycle. [Caloric reference and #464 equations](../../amines/results/prototype/epcsaft-high-t-caloric-reaction-unlock/README.md)

## Reproduction

Run from the repository root after syncing the locked environment. The runner verifies the immutable wheel, limits the campaign to three one-thread workers through agent-heavy, and writes the numerical ledgers before plotting. [Reproduction script](run.sh) · [Wave 2 packet](packet_cesar1_round4.json)

```sh
uv sync --locked
bash analyses/paper2/cesar1-round4/run.sh
```
