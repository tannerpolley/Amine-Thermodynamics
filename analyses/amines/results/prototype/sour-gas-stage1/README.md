# Single-gas H₂S solubility in aqueous MDEA

Fitting one MDEAH⁺–HS⁻ interaction lowers total-pressure ARD from **51.5% to 31.3%** on the 97 Kuranov and Kamps observations. It raises H₂S partial-pressure ARD from **52.2% to 60.7%** on all 153 held-out Jou observations. The fit removes much of the average signed bias, but substantial errors of opposite sign remain on the held-out stocks. Transfer to Jou’s partial pressures deteriorates overall. [Issue #453](https://github.com/tannerpolley/Amine-Thermodynamics/issues/453)

| Source and measured pressure | Use | Rows | B3 ARD (%) | S1 ARD (%) | B3 signed bias (%) | S1 signed bias (%) |
|---|---|---:|---:|---:|---:|---:|
| Kuranov, total | Calibration | 71 | 45.9 | 32.1 | −45.9 | −4.4 |
| Kamps, total | Calibration | 26 | 66.6 | 28.9 | −66.6 | +0.4 |
| Both, total | Calibration | 97 | 51.5 | 31.3 | −51.5 | −3.1 |
| Jou, H₂S partial | Held-out prediction | 153 | 52.2 | 60.7 | −47.8 | +1.5 |

ARD is 100 times the mean absolute value of predicted/observed − 1. Signed bias is 100 times the mean of the same signed ratio difference. The Jou prediction is the vapor mole fraction of H₂S times the calculated bubble pressure. Jou’s low-partial-pressure experiments included a flow apparatus, and nitrogen was added when necessary in the closed apparatus. Row-specific inert-gas pressures are unavailable. The calculation uses water, MDEA and H₂S in the vapor. [Bülow Eq. 28](https://doi.org/10.1021/acs.iecr.1c00176) · [Jou pp. 539–540](https://doi.org/10.1021/i200019a001)

## Source transcription and stock preparation

The [input CSV](mdea_h2s_single_gas_data.csv) preserves the source values and their printed units. Each observation identifies its role, Zotero parent, attachment, verified PDF SHA-256, page, table, half and row within that half. The three original pages were checked visually against the Zotero PDFs.

| Source and page | Stock basis | Rows by stock | Observable and conversion to Pa |
|---|---|---|---|
| Kuranov (1996), p. 1961, Table 3 | 1.9288 and 3.9868 mol MDEA/kg initial water | 35 and 36 | Tabulated 10 × total pressure in MPa, multiply by 10⁵ |
| Kamps (2001), p. 697, Table 3 | 8.001 mol MDEA/kg initial water | 26 | Tabulated 10 × total pressure in MPa, multiply by 10⁵ |
| Jou (1982), p. 540, Tables I, II and III | 1.0, 2.0 and 4.28 kmol MDEA/m³ unloaded solution | 63, 22 and 68 | H₂S partial pressure in kPa, multiply by 10³ |

The Kuranov blocks correspond to 18.69 and 32.21 wt% MDEA. Kamps corresponds to 48.81 wt%. These two studies report analytical H₂S molality on the initial-water basis. Jou reports analytical H₂S/MDEA mole ratio and temperature in °C. Three Table III rows carry footnote a, denoting observed liquid H₂S. They remain in the all-row score as comparisons with the aqueous bubble branch. Their S1 ARD is 68.2%, compared with 60.6% on the other 150 Jou rows. [Kuranov Table 3](https://doi.org/10.1021/ie950538r) · [Kamps Table 3](https://doi.org/10.1021/ie000441r) · [Jou Tables I–III](https://doi.org/10.1021/i200019a001)

Jou describes making solutions of the desired strength from distilled water and 99+% MDEA, and measuring amine by titration. The article gives molarity without the stock density, mass fraction or preparation temperature. At the requested 298.15 K and 101325 Pa, the neutral Fit A water–MDEA density determines the volume of solution containing one kg of water and a given amount of amine. We solved for the molality at which amine moles per liter of solution equal the reported molarity. Analytical H₂S molality is the reported loading times that MDEA molality. [Jou pp. 539–540](https://doi.org/10.1021/i200019a001)

| Jou stock (mol/L) | Fit A density at 298.15 K (kg/m³) | Molality at 298.15 K (mol/kg water) | Molality at 295 K (mol/kg water) | B3 ARD (%) | S1 ARD (%) |
|---:|---:|---:|---:|---:|---:|
| 1.0 | 1008.1 | 1.125 | 1.124 | 26.1 | 42.6 |
| 2.0 | 1018.0 | 2.565 | 2.562 | 51.4 | 76.5 |
| 4.28 | 1037.4 | 8.115 | 8.093 | 76.5 | 72.4 |

Kuranov later describes the three Jou molarities as referenced to **295 K**. Recomputing all 153 S1 pressures with stocks prepared at that temperature changes the pooled ARD by **−0.04 percentage points**, leaving it at 60.7% to one decimal place. Kamps independently describes the highest Jou stock as about 8.0 mol/kg. Both preparation temperatures fall below the inherited 313.15 K working range. The stock densities are model estimates. [Kuranov p. 1964](https://doi.org/10.1021/ie950538r) · [Kamps discussion of Jou, Fig. 14](https://doi.org/10.1021/ie000441r)

## Fixed declaration and bounded fit

B3 uses the Stage 0 reactive aqueous/vapor declaration, the hash-verified Paper 1 MDEA Fit A endpoint and the selected Stage 0b coefficients at stored precision. The HS⁻ segment count is 1.6686 and its Born and Debye–Hückel diameters equal σ. At 353.15 K the water–H₂S coefficient is −0.03274374 with slope +0.000135256 K⁻¹. The water–HS⁻ coefficient is +0.47175026 with slope −0.0000165414 K⁻¹. The neutral H₂S–MDEA coefficient stays zero. S1 changes only the unlike-ion dispersion coefficient. B3 reproduces the reviewed 20-row Stage 0b pressure probe to its reported precision. [Frozen declaration](../sour-gas-stage0/sources_and_parameters.json) · [Stage 0b calibration](../sour-gas-stage0b/parameters_and_calibration.json)

Twelve Kuranov observations on the nominal 413 K isotherm lie at 413.14–413.16 K. The Stage 0 H₂S dissociation declaration ends at 413.00 K. Stage 1 extends its evaluation ceiling locally to 413.16 K and evaluates the same Wangler equation at each measured temperature. This changes the H₂S reaction constant by at most 0.082% relative to 413.00 K. Both Fit A reaction validity intervals already cover all 12 states. Each pressure solve retains the Engine's parameter-domain warnings. [Wangler Eqs. 18–21 and Table 2](https://doi.org/10.1016/j.fluid.2017.12.033)

The objective gives each calibration observation equal weight in the mean squared natural logarithm of predicted/observed total pressure. All four starts (−0.2, 0, +0.5, +0.8) returned **k = +1.000** at the prescribed upper bound. A 21-point profile across [−1, +1] decreases to that endpoint. The mean squared log residual is 0.1791 there and its slope remains negative. Giving Kuranov and Kamps equal weight as sources selects the same endpoint. The data identify a constrained endpoint.

The local linearized conditional standard-error scale is 0.085. With the upper bound active, the one-sided 95% conditional profile gives **0.932 ≤ k ≤ 1.000**. The profile uses n ln[SSE(k)/SSE(1)] = 2.7055, assuming independent Gaussian log-pressure errors with a common unknown variance. Both measures condition on the fixed Fit A and Stage 0b inputs. Systematic deviations within isotherms limit their interpretation as sampling uncertainty. [Starts, profile and source weighting](calibration.json)

## Literature comparison and physical checks

Wangler Table 12 gives 19.1% on 114 observations with zero ternary fitted parameters, at 19–48 wt% MDEA, 298–393 K and loadings up to 1.8. S1 gives 31.3% on calibration and 60.7% on held-out data. Kuranov includes 413 K and Jou reaches a loading of 3.229. Wangler's cohort spans multiple sources, so those aggregate differences include differences in coverage. [Wangler §6.2.2, Figs. 15–16 and Table 12](https://doi.org/10.1016/j.fluid.2017.12.033)

Bülow SI Table S4 reports 10.3–31.4% for the following Kuranov stock/isotherm combinations. Kuranov Table 3 tabulates total pressures. Bülow’s Fig. 5 caption labels H₂S partial pressure, while its discussion describes system pressure. The published comparison retains that observable ambiguity. S1 has a larger ARD on each of the eight stock/isotherm combinations. [Bülow Fig. 5](https://doi.org/10.1021/acs.iecr.1c00176) · [Bülow SI Table S4](https://doi.org/10.1021/acs.iecr.1c00176.s001)

| MDEA (mol/kg water) | Nominal T (K) | Rows | B3 ARD (%) | S1 ARD (%) | Bülow ARD (%) |
|---:|---:|---:|---:|---:|---:|
| 1.9288 | 313 | 9 | 51.9 | 40.5 | 22.3 |
| 1.9288 | 333 | 6 | 49.1 | 39.8 | 15.7 |
| 1.9288 | 373 | 7 | 34.4 | 36.7 | 11.0 |
| 1.9288 | 393 | 7 | 29.6 | 20.7 | 10.3 |
| 3.9868 | 313 | 7 | 70.9 | 55.8 | 31.4 |
| 3.9868 | 333 | 8 | 67.4 | 34.6 | 15.7 |
| 3.9868 | 373 | 8 | 53.0 | 32.8 | 15.2 |
| 3.9868 | 393 | 7 | 43.3 | 23.1 | 13.0 |

S1 Jou signed biases are +20.0%, +35.8% and −26.8% at 1.0, 2.0 and 4.28 mol/L. Across the three stocks, the largest loading-band ARD is 113.2% on the 25 observations at 0.2 ≤ H₂S/MDEA < 0.8, with +106.9% signed bias. Above a loading of 1.4, S1 underpredicts all 33 partial pressures, with 44.6% ARD. [Source, stock, temperature and loading breakdowns](summary.json)

| Numerical check | Passed | Missed | Unavailable |
|---|---:|---:|---:|
| B3 measured states | 250 | 0 | 0 |
| S1 measured states | 250 | 0 | 0 |
| S1 stock-temperature sensitivity states | 153 | 0 | 0 |
| S1 Stage 0 sweep states | 50 | 0 | 0 |
| Adjacent H₂S partial-pressure loading increases | 40 | 0 | 0 |
| Adjacent H₂S partial-pressure temperature increases | 40 | 0 | 0 |
| Dense-liquid TPD spot checks | 18 | 0 | 0 |

Each calculated pressure met the Engine equilibrium tolerance. The smallest positive partial-pressure steps were 28.2 kPa with loading and 1.97 kPa with temperature. At 1.9288 and 8.001 mol MDEA/kg water, 313.15, 353.15 and 393.15 K, and loadings of 0.2, 0.8 and 1.4, the calculation reconstructed the reacted aqueous parent at its S1 bubble pressure. Native `eq.stability_test` optimized an additional electroneutral liquid trial from five seeds per state. All 90 trials completed with no resolved descent in tangent-plane distance, providing finite-search evidence against a second liquid at the 18 tested states. Jou’s three reported liquid-H₂S observations lie outside this grid. [Sweep and native trial records](summary.json)

## Reproduction

Run from the repository root. The calculation uses the locked, hash-checked epcsaft 0.1.2 wheel from commit 38fba6d4 and the Stage 0/0b model builders. Reactive equilibria at each trial coefficient dominate runtime. Isotherms run in up to three workers, continuation follows loading within each isotherm, and the fit reuses residuals at repeated coefficients.

```bash
AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1 uv run --locked python analyses/amines/results/prototype/sour-gas-stage1/run.py
AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1 uv run --locked pytest -q
uv run --locked ruff check analyses/amines/results/prototype/sour-gas-stage1/run.py
```

[calibration.json](calibration.json) records the fit, profile, weighting comparison, stock conversions and model hashes. [results.csv](results.csv) contains the 500 experimental arm/row calculations, 50 S1 sweep states and 153 stock-sensitivity calculations. It includes pressures, speciation, residuals, balances and solver dispositions. [summary.json](summary.json) contains the aggregated errors, all adjacent comparisons and the TPD trials.

Two complete runs produced byte-identical calibration, results and summary files. The repository suite passed 96 tests and 17 subtests with five Engine domain warnings. Ruff passed on the Stage 1 runner.
