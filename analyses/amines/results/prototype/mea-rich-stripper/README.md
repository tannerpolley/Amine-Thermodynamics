# Rich-loading absorber and stripper MEA pressure refits

[Issue #450](https://github.com/tannerpolley/Amine-Thermodynamics/issues/450) compares one joint set of MEA ePC-SAFT parameters with separate absorber and stripper refits. PAS gives the lowest pooled AARD in both added windows, at **18.8%** in the absorber and **23.2%** in the stripper. Its pooled AARD is 0.89× PA in the absorber and 0.98× PS in the stripper. Splitting the fit by unit showed no advantage in those pooled windows. PAS fails the complete #450 factor-of-two adequacy rule because the original Hilliard and Jou AARDs are 2.44× and 2.10× P0.

The four arms use the reported equations, parameter bounds, and calibration rows. P0 repeats the reported objective, PA adds the absorber window, PS adds the stripper window, and PAS adds both.

## Pressure observations

The absorber window uses the 23 held-out static observations of [#449](../../rich-mea-pressure/README.md) at nominal 40 and 60 °C (313.15 and 333.15 K) and 0.35–0.50 mol CO₂/mol MEA. The stripper window has 87 static observations from 373.15 to 393.15 K, at loadings of 0.00333–0.941 mol/mol. Both windows are for nominally 30 wt% unloaded MEA. The model uses each row's measured temperature and solvent composition.

| Window | Source | Rows | Source location |
| --- | --- | ---: | --- |
| Absorber | Aronu et al. (2011) | 15 | [§2.1, Table 4](https://doi.org/10.1016/j.ces.2011.08.042) |
| Absorber | Idris et al. (2014) | 6 | [§2.2, Table 2](https://doi.org/10.1016/j.egypro.2014.11.152) |
| Absorber | Wagner et al. (2013) | 2 | [§2, Table 6](https://doi.org/10.1021/je301030z) |
| Stripper | Jou et al. (1995) | 29 | [Experimental, Table 2](https://doi.org/10.1002/cjce.5450730116) |
| Stripper | Ma’mun et al. (2005) | 19 | [Experimental Section, Table 2](https://doi.org/10.1021/je0496490) |
| Stripper | Xu and Rochelle (2011) | 15 | [§§2.1–2.3, Eq. 1, Table 1](https://doi.org/10.1016/j.egypro.2011.01.031) |
| Stripper | Tong et al. (2012) | 12 | [§§2.2–2.3, Table 3](https://doi.org/10.1016/j.ijggc.2011.11.005) |
| Stripper | Wagner et al. (2013) | 12 | [§2, Table 6](https://doi.org/10.1021/je301030z) |

Nine of the hot Jou rows come from the retained [additional Table 2 states](../../../../../data/reference/MEA/observations/vapor_liquid_equilibrium/Jou_1995_VLE_additional_states.csv). They extend the coverage to 19.8 MPa. The loading uses the reported GC result where available and the BaCO₃ result otherwise. Xu uses each row's reported MEA molality and actual temperature. Wagner uses the ratio of the reported CO₂ and MEA molalities. Tong and Xu report partial pressures derived from equilibrium-cell pressure with solvent-vapor corrections. All 87 rows returned a pressure on wheel W at the reported endpoint.

[Inventory](inventory.csv) lists each row and the exclusion decisions. The 17 hot Aronu and 10 hot Wagner total-pressure rows do not supply an experimental partial-pressure target. Six Xu rows at 382.15–384.45 K remain pending the repository's domain and apparatus review. Three hotter Xu rows exceed the 393.15 K reaction domain. The Kim calorimeter series uses the pressure change after stepwise CO₂ addition and assumes constant solvent partial pressure. This prototype uses the dedicated static VLE series for the fit additions. Kim's seven positive hot values and two negative absorber subtraction results remain in the inventory. [Kim et al., §§2 and 3.2, Table A1-1](https://doi.org/10.1016/j.egypro.2014.11.154)

The original 307 observations include 30 Hilliard and 17 Jou CO₂ partial pressures and 39 Kiepe amine-free CO₂–water binary total pressures, for which mol CO₂/mol MEA loading is undefined. The original objective also includes eight Vinjarapu addition enthalpies in J/mol. All original identities, weights and row declarations were checked against the [reported fit](../../move/mea/reported/fit/manifest.json.gz).

## Refit calculation

The extra pressure observations use residual ln(p calculated / p observed) with scale **0.30** per point, the reported Hilliard and Jou weighting. Their weight is **11.11111111111111** in the sum of squared residuals. Each contributes half the square of its scaled residual to the reported objective. Kiepe's 39 total-pressure weights remain 1/39. Objectives under different arms sum different observations.

Each arm uses two starts on the reported parameter chart. E is the parameter vector from the [reported selected endpoint](../../move/mea/reported/fit/selection.json). B is the alternate vector from [#427's retained MEA starts](../../move/mea/reported/fit/three-starts/summary.json.gz), read from the [alternate-start declaration](../../move/mea/reported/alternate-starts/manifest.json.gz). The Engine read back both starts on that chart. The calculation uses [wheel W](https://github.com/tannerpolley/epcsaft/commit/c8867574c4d1dc4f9f35ff9f2186a13c3208c1d3), SHA-256 `48309bb7e9ccbab1f436c4e294a873e745c368bbe57e8cf14f113ad75cbb574c`. The run used the reported least-squares controls and three workers on cores 0–2, with each arm in its own user service.

The pressure rows use the existing [MEA bubble-point and source-feed code](../../../mea.py) and the [reported fit attempt and replay](../../../fit.py). Bind the reported chart, create pressure observations from the used rows in `inventory.csv` with `source_feed_request` and `pressure_record`, append the absorber and stripper rows designated by the arm, and run `fit.attempt` once for E and B. For Xu, pass the canonical source coordinates identified in the inventory to preserve the molality feed. `starts.csv` gives the optimizer stops and `parameters.csv` records the two physical start values for every coordinate.

## Arm results

| Arm | Start | Objective | Rows | Absorber AARD (%) | Stripper AARD (%) | Dugas AARD (%) |
| --- | --- | --- | --- | --- | --- | --- |
| P0 | E | 152.9324 | 307 | 34.7 | 35.0 | 42.1 |
| PA | E | 174.6440 | 330 | 21.0 | 32.0 | 30.2 |
| PS | E | 240.2658 | 394 | 25.4 | 23.7 | 31.7 |
| PAS | E | 254.1849 | 417 | 18.8 | 23.2 | 25.8 |

The two starts reached the solver's cost-change tolerance in all four arms. The existing selection rule prefers E when the replay objectives tie within the relative function tolerance of 10⁻¹⁰. For a given arm, the two starts differ by at most 0.0013 percentage points in source AARD and 0.00046 of a reported conditional standard error among the coordinates with a reported error. The arm objectives, pressure error statistics and conditional-SE movements agree at the displayed precision. Endpoint projected gradients exceeded the solver's separate gradient target, so the calculation supplies numerical convergence at the comparison precision and leaves exact stationarity and global optimality unverified.

### Pressure AARD and signed bias (%)

Each cell shows AARD / signed bias. Both statistics use the same observation rows across the four arms. The signed relative error is 100 × (calculated − observed) / observed. Signed bias and AARD are the row means of the signed and absolute errors, respectively. The Kiepe row compares total pressure in the amine-free CO₂–water binary.

| Group | Source | N | P0 | PA | PS | PAS |
| --- | --- | --- | --- | --- | --- | --- |
| Absorber | All rows | 23 | 34.7 / -34.1 | 21.0 / -18.0 | 25.4 / -23.9 | 18.8 / -13.7 |
| Absorber | Aronu | 15 | 37.0 / -37.0 | 21.2 / -21.2 | 26.2 / -26.2 | 18.5 / -16.2 |
| Absorber | Idris | 6 | 21.6 / -19.2 | 13.3 / -1.9 | 15.7 / -9.9 | 12.7 / +1.4 |
| Absorber | Wagner | 2 | 56.6 / -56.6 | 42.9 / -42.9 | 48.5 / -48.5 | 39.6 / -39.6 |
| Stripper | All rows | 87 | 35.0 / -31.1 | 32.0 / -27.3 | 23.7 / -5.3 | 23.2 / -4.8 |
| Stripper | Jou | 29 | 35.4 / -26.1 | 34.8 / -25.3 | 40.1 / -0.7 | 38.5 / -1.5 |
| Stripper | Ma’mun | 19 | 38.7 / -38.7 | 35.4 / -35.4 | 14.0 / -14.0 | 13.6 / -13.6 |
| Stripper | Tong | 12 | 37.9 / -37.9 | 31.2 / -31.2 | 14.4 / -13.1 | 13.3 / -11.4 |
| Stripper | Wagner | 12 | 28.4 / -28.4 | 26.4 / -26.4 | 9.2 / +0.6 | 11.3 / +0.0 |
| Stripper | Xu | 15 | 32.5 / -28.0 | 27.3 / -18.7 | 23.5 / -1.5 | 23.2 / +1.2 |
| Existing fitted | Hilliard | 30 | 8.3 / -3.7 | 16.6 / +10.3 | 12.9 / +8.1 | 20.3 / +18.0 |
| Existing fitted | Jou | 17 | 16.7 / +9.2 | 27.2 / +20.0 | 27.4 / +23.6 | 35.0 / +32.2 |
| Existing fitted | Kiepe | 39 | 2.7 / +0.3 | 2.7 / +0.3 | 2.7 / +0.3 | 2.7 / +0.3 |

### One-set reading

**PAS fails the complete factor-of-two adequacy rule.** The pooled PAS/PA absorber ratio is **0.89**, and the pooled PAS/PS stripper ratio is **0.98**. The following source groups exceed a factor of two.

| Group | Source | Reference | Reference AARD (%) | PAS AARD (%) | Ratio |
| --- | --- | --- | --- | --- | --- |
| existing fitted | Hilliard2008 | P0 | 8.3 | 20.3 | 2.44 |
| existing fitted | Jou1995 | P0 | 16.7 | 35.0 | 2.10 |

The group check applies the same AARD ratio to each source within a window against its dedicated fit and to the original fitted sources against P0. The largest ratio among added sources is 1.24 for hot Wagner. The joint fit improves both pooled windows compared with their dedicated fits. Its failure is on the original calibration groups, where the pressure bias also shifts positive. Separate regional fits still leave the richest absorber observations 37.3% low on average in PA and the nine high-pressure Jou observations 57.0% low in PS. Those within-region errors remain even when the other window is absent. [Exact AARD ratios](one-set.csv)

## Parameter movements

Movement is (refit − P0) divided by the reported conditional standard error. P0 reproduces the reported values, so its movements are zero. A dash denotes a bound at P0 with no conditional standard error. The value in parentheses is the refitted parameter. These errors describe the original fit locally under its active bounds.

| Parameter | Reported | Conditional SE | PA Δ/SE | PS Δ/SE | PAS Δ/SE |
| --- | --- | --- | --- | --- | --- |
| MEACOO⁻–water kᵢⱼ | -0.16606 | 0.09962 | -0.33 | +1.43 | +1.43 |
| MEAH⁺–water kᵢⱼ | -0.24595 | 0.1073 | +0.02 | -2.37 | -2.37 |
| MEACOO⁻–MEAH⁺ kᵢⱼ | -1 | — | — (-0.659) | — (-1.000) | — (-1.000) |
| MEAH⁺–water reciprocal-T slope (K) | 108.62 | 32.6 | -0.15 | +2.98 | +2.85 |
| MEAH⁺ σ (Å) | 5.0109 | 0.614 | +0.21 | -0.38 | -0.73 |
| **MEACOO⁻ σ (Å)** | 5.2002 | 0.6041 | -0.29 | +0.27 | +0.55 |
| MEA–water kᵢⱼ | -0.088312 | 0.00167 | -0.16 | +0.16 | +0.15 |
| MEA–water reciprocal-T slope (K) | -5.3829 | 2.358 | -0.15 | +0.56 | +0.48 |
| MEAH⁺ ε/kB (K) | 179.57 | 33.57 | -0.11 | -1.06 | -0.68 |
| **MEACOO⁻ ε/kB (K)** | 203.87 | 39.45 | -0.81 | +0.54 | +0.42 |
| HCO₃⁻–MEAH⁺ kᵢⱼ | 1 | — | — (+1.000) | — (-0.598) | — (-1.000) |

DEA and AMP use the two bold MEA carbamate quantities. The diameter sets the scaled DEA diameter and the AMP diameter lower bound. The dispersion energy is fixed to the MEA value in both. PAS moves those MEA donor quantities from 5.200 to 5.533 Å and from 203.87 to 220.28 K. AMP also fixes its carbamate–water interaction to the MEA value (PAS moves it from −0.1661 to −0.0231), and DEA uses the MEA cation–bicarbonate interaction (PAS moves it from +1 to −1). [Transfer declarations](../../../fit.py) · [Exact fitted values and bounds](parameters.csv)

## Dugas zero-flux pressure and liquid species

Pressures are in Pa for the nominal 7 mol MEA/kg water solution. The arms calculate CO₂ partial pressure at the bubble point for the measured temperature and loading. Dugas p* comes from the wetted wall at zero flux.

| T (K) | Loading (mol/mol) | Dugas p* (Pa) | P0 | PA | PS | PAS |
| --- | --- | --- | --- | --- | --- | --- |
| 313.15 | 0.351 | 77 | 68 | 79 | 74 | 82 |
| 313.15 | 0.432 | 465 | 274 | 348 | 312 | 360 |
| 313.15 | 0.496 | 4,216 | 1,474 | 1,945 | 1,769 | 2,077 |
| 333.15 | 0.351 | 660 | 464 | 532 | 557 | 602 |
| 333.15 | 0.432 | 3,434 | 1,732 | 2,146 | 2,152 | 2,398 |
| 333.15 | 0.496 | 16,157 | 7,293 | 9,289 | 9,272 | 10,343 |

PAS gives the lowest six-state Dugas AARD, 25.8%. It remains 50.7% low at the 313.15 K, 0.496 state and 36.0% low at the 333.15 K, 0.496 state.

Liquid species at 0.496 loading are in mol per mol of initial MEA.

| Arm | T (K) | Free MEA | MEAH⁺ | MEACOO⁻ | HCO₃⁻ | Molecular CO₂ |
| --- | --- | --- | --- | --- | --- | --- |
| P0 | 313.15 | 0.07411 | 0.4959 | 0.4299 | 0.06576 | 0.0001778 |
| P0 | 333.15 | 0.09124 | 0.4954 | 0.4133 | 0.08199 | 0.0006249 |
| PA | 313.15 | 0.07497 | 0.4958 | 0.4292 | 0.06646 | 0.0002517 |
| PA | 333.15 | 0.09243 | 0.4952 | 0.4124 | 0.08273 | 0.0008522 |
| PS | 313.15 | 0.06606 | 0.4958 | 0.4381 | 0.05765 | 0.0002032 |
| PS | 333.15 | 0.08137 | 0.4953 | 0.4234 | 0.0719 | 0.0007332 |
| PAS | 313.15 | 0.0655 | 0.4958 | 0.4387 | 0.05702 | 0.0002399 |
| PAS | 333.15 | 0.0814 | 0.4952 | 0.4234 | 0.07176 | 0.0008207 |

## Rich-loading diagnosis

Across the nine static absorber rows at 0.45–0.50 mol CO₂/mol MEA, PA reduces AARD from **52.2% to 37.3%**. The pressures still fall below all nine measurements. The source disagreement is already visible at 313.15 K and 0.496 mol/mol. Log-pressure interpolation in #449 gives 1.38–1.43 kPa for the original Jou and Hilliard groups, compared with 3.70–3.80 kPa for Wagner and Aronu at the same nominal state. Dugas reports 4.216 kPa. [#449 source comparison](../../rich-mea-pressure/README.md)

At the two Dugas 0.496 states, PA puts **0.429 and 0.412 mol of carbamate per mol MEA** at 313.15 and 333.15 K. That is **86.5% and 83.1% of the liquid carbon**. The corresponding free MEA amounts are about 0.075 and 0.092 mol/mol. The rest of the carbon is predominantly bicarbonate. The model therefore has both free amine and non-carbamate carbon at these states. The approach to 0.5 mol/mol is a known change in MEA speciation as molecular MEA is depleted and bicarbonate grows. [Böttinger et al., §7 and Figs. 6–7](https://doi.org/10.1016/j.fluid.2007.09.017)

A bounded pressure calculation increased PA's MEAH⁺ dispersion energy divided by Boltzmann's constant by **15 K**, within the reported parameter bounds. The PA pressure derivative gave an approximately 1.8-fold increase near rich loading for this change. Direct evaluation reduced AARD on the nine richest static rows from **37.3% to 10.8%**, and moved the Dugas 0.496 pressures from **1.95 to 3.48 kPa** and **9.29 to 16.05 kPa**. Carbamate changed by only **+0.0017 and +0.0020 mol/mol MEA**. Over the entire 23-row absorber window, the log-pressure cost rose from **13.6 to 15.8** as other rows overshot. The cost of the original observations rose from **161.1 to 252.8**. The tested chemistry permits higher rich-loading pressure at these states with little change in carbamate. The probe shows the trade-off with agreement on the original observations under the reported objective and bounds. Global attainable fit quality remains open. [Pressure and species response](pressure-sensitivity.csv)

Dugas reports ±5% uncertainty in loading and pressure and ±1 K in temperature. Loading uncertainty matters near 0.50 because the pressure rises steeply there. The Dugas measurements are a zero-flux wetted-wall comparison independent of these four fits, while fit agreement in each added window is calibration evidence. Calculated species amounts verify the model's material and charge balances and leave physical speciation at the Dugas states unmeasured. [Dugas and Rochelle, Experimental Methods and Table 1](https://doi.org/10.1021/je101234t) · [2013 correction](https://doi.org/10.1021/je400717h)

## Starts and retained values

| Arm | Start | Objective | Iterations | Solver stop | Fit time (s) |
| --- | --- | --- | --- | --- | --- |
| P0 | E | 152.93240227 | 0 | converged | 3.7 |
| P0 | B | 152.93240227 | 57 | converged | 97.9 |
| PA | E | 174.64396914 | 19 | converged | 44.4 |
| PA | B | 174.64396915 | 70 | converged | 156.8 |
| PS | E | 240.26578906 | 49 | converged | 136.2 |
| PS | B | 240.26578905 | 67 | converged | 212.1 |
| PAS | E | 254.18485797 | 53 | converged | 150.1 |
| PAS | B | 254.18485797 | 54 | converged | 168.8 |

All 1,448 fitted rows across the four selected endpoints returned pressures or the other declared fitted quantities at their equilibrium tolerance. The P0 objective replay reproduced 152.93240226989005, and its 29 Aronu, Idris, Wagner and Dugas pressures reproduced #449. Both Dugas 0.496 states closed CO₂, MEA and charge balances for each start. An independent reduction from the retained CSVs reproduced the objectives, pressure summary and one-set ratios. The display check exited 0.

- [Start outcomes and iteration histories](starts.csv)

- [Native and replayed objective observations for every start](objective-residuals.csv)

- [Pressure rows and errors for every start](pressure.csv) and [source-level means](pressure-summary.csv)

- [Stripper pressures evaluated at the reported endpoint before fitting](stripper-reported-endpoint.csv)

- [Dugas species amounts and balances](dugas-speciation.csv)

This prototype used two starts per arm and a one-coordinate pressure probe. Additional starts, new data acquisition, phase stability, column calculations and DEA/AMP refits are outside the work. The independent #450 review reproduced the retained results. Investigator promotion remains open.
