# Aqueous amine blend transfer and stripper screening

[Issue #461](https://github.com/tannerpolley/Amine-Thermodynamics/issues/461) and [PZ Stage 4](https://github.com/tannerpolley/Amine-Thermodynamics/issues/454)

**MDEA Fit A closes the sampled 30–50 wt% operating grid through 403.15 K.** Its independent high-temperature pressure errors range from 4.7% to 33.9% by campaign. Transferring the MEA carbamate–cation interaction improves MEA + MDEA pressure AARD from **129.3% to 76.5%**, with **49.7%** after fitting one pair. Transferring the same coefficient from PAS′ worsens agreement. Fitting one MDEA + PZ pair to Kamps improves its source AARD to **40.0%** and worsens both independent campaigns. **DEA + MDEA** is the lowest complete-duty case with good pressure agreement and clean sampled fluid searches at both 110 and 120 °C. The lower nominal MEA + MDEA duties accompany substantial pressure error and a rich-top fluid descent at 110 °C.

## MDEA Fit A through 403.15 K

The grid covers MDEA mass fractions 0.30, 0.35, 0.40, 0.45 and 0.50 on an unloaded basis, temperatures 303.15–403.15 K by 10 K and loadings 0.05–0.70 mol CO₂/mol MDEA by 0.05. **770/770** bubble states closed, including **70/70** at 403.15 K. The peak solver-row residual was 1.01 × 10⁻¹². Both total and CO₂ partial pressures increased in all 715 adjacent loading comparisons and all 700 adjacent temperature comparisons. At 403.15 K the grid spans 0.302–9.283 MPa total pressure. These are numerical evaluations, including 420 rows carrying endpoint EOS domain warnings. [Grid](mdea_grid.csv)

The native fluid TPD check examines liquid parents at max(100 kPa, 1.05 × bubble pressure) at three mass fractions, three loadings and five temperatures including 403.15 K. **45/45** searches completed with 450 trials, zero descents and zero unresolved trials. All nine 403.15 K parents had the same finite-search disposition. A resolved descent identifies a lower-Gibbs direction in the declared fluid problem. The absence of a witness applies to the specified trial set. [TPD trials](tpd_mdea_audit.json.gz)

The reported properties ledger provides the experimental comparison. Its producing wheel is the reported-fit wheel, with immutable identity in the extracted rows. The locked wheel used here generated the new operating grid and is the qualified replay wheel for the reported fits.

| Source and observable at or above 373 K | Role | Scored / measured | AARD |
|---|---|---:|---:|
| Kuranov loaded total pressure | Fit | 29 / 29 | 4.0% |
| Kuranov unloaded total pressure | Fit | 4 / 4 | 1.7% |
| Kim total pressure | Fit | 21 / 21 | 1.8% |
| Ermatchkov CO₂ partial pressure | Comparison | 32 / 32 | 33.9%, all low |
| Temperature-corrected Kamps total pressure, single MDEA | Comparison | 7 / 7 | 21.4%, all low |
| Kuranov at about 413 K, total pressure | Comparison | 11 / 11 | 4.7% |
| Merkley integral heat, reported comparison | Comparison | 2 / 2 | 0.4% |
| Merkley integral heat to half loading | Comparison | 3 / 6 | 7.6% |
| Merkley additional integral heat | Comparison | 1 / 4 | 6.3% |

The six available high-temperature heat comparisons are at 388.71 K. The other six rows are at 422.04 K and refuse thermochemistry outside the retained interval. The maximum absolute heat error among the six available rows is 7.04 kJ/mol CO₂. The reported ledger provides no measured heat assessment near 403.15 K. For literature context, Wangler et al. report about 19.7% pressure deviation in their ePC-SAFT assessment and analyze MDEA heat by separately combining reaction and physical dissolution contributions. Its composition and data selection differ from these comparisons. [Extracted evidence and source roles](mdea_high_temperature_evidence.csv) · [Wangler et al. (2018), Table 11 and heat method](https://doi.org/10.1016/j.fluid.2017.12.033)

## Binary blend pressure and phase behavior

The models retain each amine endpoint and its source reaction coefficients, use a shared water/CO₂/ion base, and use the precursor's Wolbach–Sandler association construction. The native reaction windows are restored after assembly. Arm zero leaves the new cross-ion coefficient at zero. Arm transfer copies the corresponding single-amine carbamate–cation coefficient. Arm fit minimizes mean squared log-pressure error across the designated source campaign, screening coefficients from −1.0 to 0.8 and refining around the best grid value. All other coefficients are frozen. For the Austgen and molarity-based MDEA + PZ rows, the unloaded aqueous feed uses 298.15 K and 101.325 kPa for the composition conversion. The water amount is frozen across arms. Loading uses total analytical amine molecules, including one in the denominator per PZ molecule. [Blend parameters and limits](blend_parameters.json) · [Fit evaluation ledger](blend_fit_evaluations.csv)

| Blend / pressure campaign | Measured rows | Zero AARD | Transfer AARD | Fitted AARD | Fitted cross coefficient |
|---|---:|---:|---:|---:|---:|
| MEA P0 + MDEA / Austgen Table III | 16 | 129.33% | 76.49% | 49.74% | −0.7367 |
| DEA + MDEA / Austgen Table IV | 16 | 17.96% | 17.96% | 18.06% | −0.1625 |
| MEA PAS′ + MDEA / Austgen Table III | 16 | 107.81% | 272.27% | — | — |
| MDEA + PZ / Kamps Table 4, total pressure | 10 | 44.17% | 44.17% | 40.03% | −0.9217 |
| MDEA + PZ / Derks, CO₂ partial pressure | 84 | 77.90% | 77.90% | 110.98% | Kamps fit |
| MDEA + PZ / Bishnoi, CO₂ partial pressure | 13 | 41.09% | 41.09% | 65.11% | Kamps fit |
| MEA + AMP / Choi, 15/15 wt% fit | 23 | 41.25% | 33.70% | 55.85% | +0.7553 |
| MEA + AMP / Choi, 9/21 wt% comparison | 22 | 27.47% | 41.30% | 33.56% | 15/15 fit |
| MEA + AMP / Choi, 21/9 wt% comparison | 23 | 104.95% | 106.49% | 114.67% | 15/15 fit |

The inherited MEA coefficient is −1.0 for both MEA endpoints. The resulting P0 pressure gain supports the carbamate–counterion mechanism identified by Austgen, while the PAS′ result shows sensitivity to the MEA parameterization. The DEA and PZ donors supply zero for the corresponding own-cation pairs. A fitted DEA pair slightly improves the log-pressure objective while AARD changes by 0.10 percentage points. For MEA + AMP the −1.0 transfer reduces 15/15 wt% AARD and raises error at both other compositions. The +0.7553 fit slightly improves the 15/15 log-RMSE from 1.081 to 1.066 while increasing AARD. The 21/9 AARD is sensitive to one printed 0.025 kPa row, where all predictions are about 0.45–0.51 kPa. Keeping the other 22 observations gives AARDs of 25.1%, 33.4% and 31.1%, respectively. For AMP + MDEA, the AMP donor contributes zero and both arms give 42/42 smoke solves. The public Kontos et al. abstract identifies a matching experimental campaign. Verified tabular pressure rows were unavailable for scoring here. [Pressure predictions](blend_predictions.csv) · [Smoke grid](blend_smoke.csv) · [Austgen et al. (1991), Tables III–IV and blend discussion](https://doi.org/10.1021/ie00051a016) · [Choi et al. (2020), Table 3](https://doi.org/10.1021/acsomega.0c04046) · [Kontos et al. (2023)](https://doi.org/10.1016/j.fluid.2023.113800)

Kamps's Pitzer model predicts its Table 4 total pressures within about 35% from ternary parameters (pp. 2667–2669). Derks et al.'s electrolyte EOS correlation reports 6.5% for the same ten Kamps points and 27.2%, 16.2% and 19.6% over its three independent measurement groups (Tables 14 and 16). Frailie's e-NRTL regression includes several MDEAH⁺ interactions with PZ carbamate species and uses solubility, loaded heat capacity and amine volatility for blend calibration (Tables 3-11 and 3-12). Bishnoi's e-NRTL model jointly used VLE and NMR evidence. The one-pair ePC-SAFT correlation here improves the high-loading Kamps points modestly and degrades the lower-pressure comparisons. [Kamps et al. (2003)](https://doi.org/10.1002/aic.690491019) · [Derks et al. (2010)](https://doi.org/10.1016/j.jct.2009.07.025) · [Frailie (2014)](https://sites.utexas.edu/rochelle/wp-content/uploads/sites/3310/2015/02/Peter_Frailie_Dissertation_2014.pdf) · [Bishnoi and Rochelle (2002)](https://doi.org/10.1021/ie0103106)

The blend benchmark closes **701/701** source-coordinate evaluations, of which 48 are predictions at Derks loadings with unreported pressure. It also closes **1,118/1,118** optimizer evaluations and **336/336** smoke states. CO₂ partial pressure increased in all 288 adjacent smoke comparisons. **64/64** fluid searches completed with 780 trials. Twelve parents had 54 resolved dense descents, with zero gas descents or unresolved trials. The worst value is TPD/RT = −0.20367 for MEA PAS′ + MDEA transfer at 313.15 K and loading 0.15. For MDEA + PZ at 313.15 K, the zero/transfer arms descend at 0.50 (−0.14856) and the fit descends at 0.15 (−0.06249) and 0.50 (−0.00128). All six corresponding 393.15 K searches found no witness. [Native trial ledger](tpd_blend_benchmark.json.gz) · [Pressure figure PNG](figures/fig1_blend_cross_ion_fix.png) · [Vector PDF](figures/fig1_blend_cross_ion_fix.pdf)

## Common absorber–stripper screen

The rich loading solves to 5 kPa CO₂ at 40 °C, and each lean loading solves to 10 kPa CO₂ at the indicated stripping temperature. The blends in this screen use the transfer arm. Integrated desorption heat uses liquid enthalpy at rich and lean loadings at a common pressure above both bubbles, plus the removed pure CO₂ vapor enthalpy. Steam duty uses the hot rich-top water/CO₂ vapor ratio and the pure-water latent heat at the stripping temperature. Sensible heat uses the equilibrium heat capacity at the temperature and loading midpoints times a 10 K exchanger approach. All duties are per tonne of CO₂ desorbed. The endpoint pressures differ between locations. This is an equilibrium screening sum for the stated construction, with process configuration and real equipment duty outside its basis.

| Solvent, unloaded wt% | Capacity 110 / 120 °C (mol/kg) | Capacity at 120 °C (mol/mol) | 120 °C des / vap / sens (GJ/t) | Total 110 / 120 / 130 °C (GJ/t) |
|---|---:|---:|---:|---:|
| MEA P0, 30 | 1.273 / 1.557 | 0.317 | 1.82 / 0.30 / 0.55 | 2.82 / 2.68 / — |
| MEA PAS′, 30 | 1.333 / 1.605 | 0.327 | 1.86 / 0.25 / 0.54 | 2.79 / 2.66 / — |
| DEA, 30 | 0.921 / 0.995 | 0.349 | 1.61 / 0.27 / 0.92 | 2.91 / 2.80 / 2.71 |
| MDEA, 50 | 0.715 / 0.743 | 0.177 | 1.47 / 0.30 / 1.07 | 2.96 / 2.84 / 2.70 |
| AMP, 30 | 1.372 / 1.464 | 0.435 | 1.58 / 0.27 / — | — / — / — |
| MEA + MDEA, 15 / 35 | 2.077 / 2.245 | 0.416 | 1.26 / 0.07 / 0.37 | 2.43† / 1.70 / — |
| DEA + MDEA, 15 / 35 | 1.014 / 1.082 | 0.248 | 1.58 / 0.25 / 0.75 | 2.69 / 2.59 / 2.49 |
| MDEA + PZ, 45 / 5 | 0.799 / 0.855 | 0.196 | 1.60 / 0.32 / — | — / — / — |

† The 110 °C MEA + MDEA rich-top parent at 1.494 MPa gave TPD/RT = −0.00426 with two dense descent trials. Its converged homogeneous heat and capacity remain in the ledger as conditional values. At 120 °C the corresponding hot rich bubble rises from 1.423 to 2.601 MPa. With common liquid pressure fixed at 2.731 MPa and both loadings fixed, heating from 110 to 120 °C changes the homogeneous desorption heat from 84.82 to 52.70 kJ/mol. At 110 °C changing the liquid pressure alone shifts that value by 0.10 kJ/mol, and lowering the lean loading at the high pressure shifts it by 0.24 kJ/mol. The large duty swing is therefore primarily a temperature response of this modeled state. [Fixed-pressure, fixed-loading diagnostic](mea_mdea_duty_diagnosis.csv)

Across the complete duty sums the nominal order at 110 and 120 °C is MEA + MDEA, DEA + MDEA, MEA PAS′, MEA P0, DEA and MDEA. At 130 °C, DEA + MDEA is at 2.49 GJ/t, with MDEA and DEA both about 2.70 GJ/t. AMP and MDEA + PZ have partial duties at 110 and 120 °C. At 120 °C MDEA + PZ gives 15% more capacity than 50 wt% MDEA and raises the measured components of the screening duty from 1.77 to 1.92 GJ/t. The totals require an adopted PZ heat-capacity record. [Screen CSV](stripper_screen.csv) · [Duty figure PNG](figures/fig2_full_amine_stripper_screening.png) · [Vector PDF](figures/fig2_full_amine_stripper_screening.pdf)

Wet equilibrium vapor mole fractions are available for every volatile amine at absorber exit, stripper rich top and stripper lean exit. At 120 °C the lean-exit MDEA and PZ values for the 45/5 blend are 801 and 951 ppm, from 26.7 and 2.6 ppm at absorber exit. The single-amines' absorber to lean-exit values are MEA P0 37.8 → 3,959 ppm, MEA PAS′ 43.2 → 4,299, DEA 0.1 → 25.7, MDEA 22.7 → 758 and AMP 678 → 11,615. These values describe the calculated vapor at the stated interface points. [All outlet pressures and vapor fractions](stripper_screen.csv)

The 24 cases give 15 complete duty sums, four partial sums and five reaction-window refusals. The solver retained 388 successes and ten refusals across 398 bubble evaluations, including the loading search points. The maximum CO₂ target residual was 0.00081 Pa. The 46 reachable TPD parents among 51 requested completed their 499 trials. One parent had a dense descent, and five 130 °C rich-top parents were unavailable with their bubble states. [All bubble evaluations](stripper_states.csv) · [Caloric states](stripper_caloric.csv) · [TPD trials](tpd_stripper_screen.json.gz)

## Engine and model capability gap ledger

| Limit | Numerical evidence and consequence |
|---|---|
| Executable reaction ceilings | MDEA Fit A uses 288.71–422.04 K and completes the 403.15 K grid. DEA and DEA + MDEA close at 403.15 K. MEA P0, PAS′ and MEA + MDEA stop at 393.15 K, AMP at 393.20 K and the MDEA + PZ P1–P5 window at 395.00 K. At 403.15 K the five models give ten typed reaction-reference refusals across lean search and rich top. |
| EOS applicability versus reaction windows | At 403.15 K MDEA closes all 70 grid states while the model emits EOS applicability warnings. Fitted pressure agreement, independent pressure agreement and equilibrium closure are separately evidenced. |
| Caloric coverage | AMP Fit A and the PZ A12 packet lack neutral-amine Cp. A zero ideal-gas reference for the missing neutral amine supports equal-temperature enthalpy differences at conserved analytical amine amount. The four AMP and MDEA + PZ cases keep this desorption heat and steam duty with sensible and total values unavailable. The shared water ideal-gas record ends at 400 K. At 403.15 K saturated water has no direct total enthalpy, but its residual vapor–liquid enthalpy jump gives 39.591 kJ/mol. A balanced same-temperature water gauge enables the available 403.15 K desorption heats. Its direct comparison at 393.15 K changes desorption heat by less than 2.0 × 10⁻⁸ J/mol. The 130 °C sensible estimate uses a 358.15 K midpoint within the water Cp interval. [Water reference](stripper_water_reference.json) · [Gauge check](mea_mdea_duty_diagnosis.csv) |
| Physical CO₂ in loaded MEA | The retained Wong 2016 check gives fugacity-basis physical Henry biases of −69.82% (P0) and −56.12% (PAS′). At 303.15 K the measured apparent-to-fugacity corrected values rise from 3,554 to 3,634 Pa·m³/mol. Fit A falls from 1,223 to 765 across those points. This salting-in response limits extrapolation of blends containing the same MEA base into highly loaded, high-pressure operation. [Retained physical CO₂ ledger](../low-hanging-checks/physical_co2.csv) |
| PZ vapor support and charge-neutral reference | The blend admits H₂O, CO₂, MDEA and PZ to vapor. A12's neutral zwitterion, HPZCOO, is liquid-only. The precursor blend rule divides charge compensation by cation count. PZH₂²⁺ then leaves +0.25 in charge-weighted reference ratios, and the Engine refuses reaction R1 before numerical iteration. The initial declaration refused all 220 attempted PZ source-coordinate states and all 42 attempted PZ smoke states across zero and transfer arms. Dividing by summed cation charges zeros the reference charge and enables the corrected solves. This is a blend declaration correction. |
| Cross-ion transfer and identification | The P0 transfer improvement leaves a 76.5% pressure AARD. PAS′ worsens to 272.3%. DEA inherits zero. MDEA + PZ inherits zero, and one calibrated pair worsens both independent datasets. These results constrain the utility of a universal inherited scalar coefficient. |
| Phase and precipitation scope | The native finite-bank checks find 11 blend parents and one operating parent with dense-fluid descents despite closed bubble solves. The most negative MDEA + PZ descent occurs at 40 °C and loading 0.50 for the zero and transfer arms. The study admits fluid trials with the declared vapor support. Loaded solid stability and explicit lower-Gibbs multiphase tie lines remain separate qualification questions. |

## Source and run receipts

| Transcribed source | Rows | Verified PDF SHA-256 |
|---|---:|---|
| [Kamps (2003), Table 4](kamps_table4.csv), Zotero parent H7EYIXSK, attachment VSVC3FEB, PDF p. 6, printed p. 2667 | 10 measured blend pressures | `a6538ac98dd5b5442a9620389ce16f6e9ed40a1e74f7a71c999671f69d0a3c8d` |
| [Derks (2006), Tables 8.6–8.10](derks_vle.csv), printed pp. 177–179 | 100 blend states, 84 measured pressures | `7e2a237777029425322857f177279627a6195d2663c45fce496a20e1f19d1476` |
| [Bishnoi (2000), Table 5.7](bishnoi_table57.csv), PDF p. 139, printed p. 116, visually checked against the scanned table | 13 measured blend pressures | `d09171eb56dae09ec33aaf9bb79bab94e3afd0268bdd232847e6c1ca0da2b785` |
| [Choi (2020), Table 3](choi_table3.csv), Zotero parent 9EXHA4ZC, attachment Q3FE7CT8, PDF p. 6, printed p. 28743 | 68 measured blend pressures | `a2e4d2f65ea9d7e8ced9d4642f368f2e643e20652b198053bb889880a8bab62d` |
| Austgen (1991), read through the retained Tables III and IV in the precursor | 32 measured blend pressures | `8c0a6a57e5bf9e28b1f9da8022d54290506fe04b4286b6494ef8a44fd924f8db` |

Kamps uses 1.975 mol MDEA and 1.966 mol PZ per kg water, with total pressures 0.1807–6.400 MPa at 353.14 K. Derks uses CO₂ partial pressure and leaves 16 pressure cells blank. The printed 0.838 loading with a blank pressure is retained as printed. Bishnoi uses CO₂ partial pressure and estimates ±30% pressure and ±5% loading measurement error. The numerical thesis table covers the same 8 + 5 blend measurements cited from Bishnoi and Rochelle (2002) by Derks et al. DOI searches of the local Zotero library returned no Bishnoi and Rochelle (2002), Xu (1998), or Liu (1999) article record. Xu and Liu primary pressure tables and the additional Dawodu and Speyer campaign PDFs could not be retrieved as hash-verifiable local files in this study. The retained source list supplies the measured pressures used here. [Derks thesis](https://ris.utwente.nl/ws/portalfiles/portal/6086891/thesis_Derks.pdf) · [Bishnoi thesis](https://sites.utexas.edu/rochelle/wp-content/uploads/sites/3310/2015/02/Bishnoi_Dissertation_2000.pdf)

From the repository root, set `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, and `AGENT_HEAVY_CORES=3`. Run `sources.py` using `uv run --locked python`, then run `run.py mdea_audit`, `run.py blend_benchmark` and `run.py stripper_screen` using `agent-heavy timeout 900s uv run --locked python` and the prototype script paths. Run `run.py duty_diagnosis` after the screen, then `summarize.py` and `plot.py` using the locked environment. The largest cost is the repeated reactive bubble calculations for the one-coordinate fit and native stability trials. Fitting uses the designated source rows and caches repeated coefficient evaluations. The duty search caches each computed state. [Retained counts, scores and immutable input hashes](summary.json)

Engine `epcsaft==0.1.2`, commit `38fba6d496b64f932c3235359f86fc4ffa7393cf`, wheel SHA-256 `9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1`. Base `07f9480d638417c553d21d25f3a8f0a30626157e`. The locked manuscript display check exited 0 and read 27 tables, 17 figures and 154 records. The reported-amine-base and caloric-anchor tests passed 5/5. Both PNGs were checked visually at full and reduced sizes, and the two PDFs contain vector panels.
