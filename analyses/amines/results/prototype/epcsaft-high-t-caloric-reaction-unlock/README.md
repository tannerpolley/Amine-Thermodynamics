# High-temperature caloric and reaction-window prototype

Issue [#464](https://github.com/tannerpolley/Amine-Thermodynamics/issues/464) is an exploratory screen. The extended declarations produced **27/27 complete duties**, including all nine cases at 130 °C, with no missing sensible duties or 403.15 K water-enthalpy or reaction-window refusals. All 44 Morlando rows, 20 Li rows and six Merkley calculations now return values. Five Li rows at 160 °C use a separate numerical diagnostic above the 150 °C prototype. The pressure errors and one dense-fluid descent limit use to screening. No model was refitted.

## Duty screen

The absorber is at 40 °C and 5 kPa CO₂. Each stripper lean loading targets 10 kPa CO₂ at the indicated temperature. The hot desorption calculation uses $H_{lean}+\Delta n_{\mathrm{CO_2}}h_{\mathrm{CO_2},v}-H_{rich}$ at the common pressure $\max(100\,\mathrm{kPa},1.05P_{bubble,rich})$. The steam calculation multiplies the hot rich-top equilibrium water/CO₂ vapor mole ratio by the ePC-SAFT saturated-water enthalpy jump. Sensible duty uses the equilibrium liquid heat capacity at temperature and loading midpoints and a 10 K exchanger approach, as in issue #461. Each heat term is divided by the swing on the same analytical feed basis. Solvent mass is the unloaded stock mass.

Single-amine mass fractions are 30% for both MEA arms, DEA and AMP, and 50% for MDEA. Blend fractions are 15% MEA or DEA plus 35% MDEA, 45% MDEA plus 5% PZ, and 26.6% AMP plus 12.8% PZ for CESAR1. MEA+MDEA, DEA+MDEA and MDEA+PZ use the #461 transfer arms. CESAR1 uses the prior C2a coefficients and its fixed-shared PZ endpoint. The vapor retains water, CO₂ and the neutral parent amines. [Duty and volatility ledger](stripper_duty.csv)

| Solvent | Stripper (°C) | Swing (mol/kg unloaded) | Desorption (GJ/t CO₂) | Steam (GJ/t CO₂) | Sensible (GJ/t CO₂) | Total (GJ/t CO₂) |
|---|---:|---:|---:|---:|---:|---:|
| MEA P0 | 110 | 1.273 | 1.804 | 0.345 | 0.675 | 2.823 |
| MEA P0 | 120 | 1.557 | 1.824 | 0.301 | 0.551 | 2.677 |
| MEA P0 | 130 | 1.806 | 1.830 | 0.270 | 0.475 | 2.574 |
| MEA PAS′ | 110 | 1.333 | 1.850 | 0.294 | 0.649 | 2.793 |
| MEA PAS′ | 120 | 1.605 | 1.865 | 0.253 | 0.538 | 2.656 |
| MEA PAS′ | 130 | 1.837 | 1.864 | 0.224 | 0.469 | 2.557 |
| DEA | 110 | 0.921 | 1.591 | 0.323 | 0.997 | 2.911 |
| DEA | 120 | 0.995 | 1.608 | 0.268 | 0.923 | 2.800 |
| DEA | 130 | 1.049 | 1.607 | 0.228 | 0.874 | 2.710 |
| MDEA | 110 | 0.715 | 1.499 | 0.357 | 1.102 | 2.958 |
| MDEA | 120 | 0.743 | 1.468 | 0.303 | 1.066 | 2.837 |
| MDEA | 130 | 0.762 | 1.390 | 0.268 | 1.044 | 2.702 |
| AMP | 110 | 1.372 | 1.569 | 0.321 | 0.676 | 2.565 |
| AMP | 120 | 1.464 | 1.578 | 0.269 | 0.632 | 2.480 |
| AMP | 130 | 1.531 | 1.567 | 0.234 | 0.603 | 2.404 |
| MEA+MDEA † | 110 | 2.077 | 1.930 | 0.089 | 0.406 | 2.425 |
| MEA+MDEA | 120 | 2.245 | 1.257 | 0.072 | 0.374 | 1.704 |
| MEA+MDEA | 130 | 2.391 | 1.219 | 0.085 | 0.349 | 1.653 |
| DEA+MDEA | 110 | 1.014 | 1.588 | 0.299 | 0.800 | 2.686 |
| DEA+MDEA | 120 | 1.082 | 1.585 | 0.250 | 0.751 | 2.586 |
| DEA+MDEA | 130 | 1.131 | 1.552 | 0.218 | 0.720 | 2.490 |
| MDEA+PZ | 110 | 0.799 | 1.614 | 0.370 | 1.059 | 3.044 |
| MDEA+PZ | 120 | 0.855 | 1.602 | 0.316 | 0.985 | 2.902 |
| MDEA+PZ | 130 | 0.894 | 1.546 | 0.279 | 0.937 | 2.763 |
| CESAR1 | 110 | 1.922 | 1.724 | 0.286 | 0.525 | 2.534 |
| CESAR1 | 120 | 2.094 | 1.736 | 0.240 | 0.482 | 2.457 |
| CESAR1 | 130 | 2.214 | 1.721 | 0.206 | 0.456 | 2.382 |

† The 110 °C MEA+MDEA rich-top liquid has two dense descent trials at $\mathrm{TPD}/RT=-0.00425772$ and 1.49435 MPa, reproducing #461. Its homogeneous duty is conditional. In #461's fixed-pressure and fixed-loading diagnostic, raising the temperature from 110 to 120 °C moved the desorption heat from 84.82 to 52.70 kJ/mol. The isolated pressure and lean-loading changes were 0.10 and 0.24 kJ/mol. [Prior duty diagnostic](../amine-suite-stripper-blends/mea_mdea_duty_diagnosis.csv)

All 515 screen bubble evaluations converged at the declared residual tolerance, including 109/109 at 130 °C. The largest residual was $8.87\times10^{-13}$ against $10^{-10}$. Maximum absorber and lean pressure-target errors were 0.000101 Pa and 0.000805 Pa. All 81 liquid caloric states returned both total enthalpy and equilibrium heat capacity. The two-sided liquid and vapor TPD search completed on all 63 endpoint parents (700 trials), with 62 parents without a resolved descent, two dense descents on one parent, zero vapor descents and zero unresolved trials. TPD uses the precursor's compressed liquid at the larger of 1 bar and 1.05 times the endpoint bubble pressure. The finite fluid search carries no solid-phase or equipment guarantee. [Bubble ledger](stripper_states.csv) · [Calorics](stripper_caloric.csv) · [TPD trials](stripper_tpd.json.gz) · [Duty figure PNG](figures/fig1_complete_9solvent_stripper_duty.png) · [Vector PDF](figures/fig1_complete_9solvent_stripper_duty.pdf)

## Water and neutral amine calorics

The lower water Shomate interval retains the adopted coefficients. Its continuation from 400 to 500 K fits the ideal-gas $C_p$ from IAPWS-95 Eq. 5 and Table 1, with $C_p$, enthalpy and entropy matched at 400 K. The enthalpy and $C_p$ results below the join are unchanged in the 373.15, 383.15 and 393.15 K checks. IAPWS saturation values use phase enthalpies from the R6-95 water equation, evaluated independently with iapws 1.5.4 (SHA-256 of its implementation file `be35ddb6210449f818c33dd39953f6130a7803e91e8253ce6ba7bcbacd15ddaa`). The official R6-95 PDF SHA-256 is `512879217b94f4d0741c88cab743d41098268914d538d73e680a736cb1c3aad7`. The Chemistry WebBook water vapor Shomate interval begins at 500 K, so it does not supply the low-temperature continuation. [IAPWS R6-95](https://iapws.org/technical-guidance/release/IAPWS-95) · [NIST water ideal-gas record](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7732185&Mask=1) · [IAPWS reference values](iapws95_reference.csv)

| T (K) | ePC-SAFT latent (kJ/mol) | IAPWS-95 latent (kJ/mol) | Relative difference | ePC-SAFT saturated vapor Cp (J/mol K) | IAPWS-95 saturated vapor Cp (J/mol K) |
|---:|---:|---:|---:|---:|---:|
| 373.15 | 40.93320 | 40.64972 | +0.697% | 34.699 | 37.473 |
| 383.15 | 40.49222 | 40.16767 | +0.808% | 34.910 | 38.271 |
| 393.15 | 40.04509 | 39.67168 | +0.941% | 35.142 | 39.219 |
| 403.15 | 39.59095 | 39.15974 | +1.101% | 35.397 | 40.334 |
| 423.15 | 38.65797 | 38.07970 | +1.519% | 35.982 | 43.127 |
| 500.00 | 34.60942 | 32.91476 | +5.149% | 39.488 | 62.388 |

The total-enthalpy jump agrees with the ePC-SAFT residual jump within $3.64\times10^{-11}$ J/mol. At the same temperature the ideal-gas term cancels between phases exactly, so an extension of that term alone cannot make the two different equations of state give identical latent heats. Across the four required temperatures the remaining ePC-SAFT bias is +0.70% to +1.52% in latent heat and −7.40% to −16.57% in saturated vapor heat capacity. The ideal-gas term itself agrees with IAPWS within a relative $3.6\times10^{-7}$ at the retained checkpoints. At the 500 K endpoint, the direct enthalpy remains finite and the saturated-state differences are larger. The duty calculation retains the internally consistent ePC-SAFT values. [Water closure ledger](water_closure.csv) · [Exact reference comparison](summary.json)

Neutral PZ uses Joback and Reid Eq. 9 and Table III p. 237. Four ring CH₂ and two ring NH groups account for C₄H₁₀N₂, with the published constant corrections. The resulting ideal-gas $C_p$ at 500 K is 163.15 J/(mol K). The check against Concepción et al.'s unloaded water–PZ liquid in Table 8 uses the neutral binary ePC-SAFT branch at 10.01 wt% PZ and 0.1 MPa. The model gives 4.0425, 4.0756 and 4.1061 kJ/(kg K) at 313.15, 333.15 and 353.15 K, against 4.066, 4.167 and 4.205, respectively. The respective differences are −0.58%, −2.19% and −2.35% against 1% expanded experimental uncertainty. This check assesses the liquid model plus estimated ideal-gas contribution together. It provides no direct gas-phase accuracy measure. AMP uses the #460 Joback record over its 273–450 K declaration, including the original Andreeva single-temperature comparison at 298.15 K. [Joback and Reid](https://doi.org/10.1080/00986448708960487) · [Concepción et al.](https://doi.org/10.1016/j.molliq.2023.121575) · [PZ gas check](pz_gas_500K.json) · [PZ aqueous check](pz_aqueous_cp.csv) · [AMP ideal-gas Cp](../amp-stripper-extension/ideal-gas-cp.json)

## Reaction sources and application bounds

Each prior reaction keeps its coefficients, stoichiometry, pressure convention and standard state. The executable upper bounds that were below 423.15 K now reach it. Higher original limits remain available for the reactions that already had them. The CESAR1 predecessor admitted 293.15–403.15 K for every reaction. The window ledger records that prior range separately from the AMP donor bounds of 298.15–393.20 K, the PZ donor bounds of 283.15–395.00 K and the prototype bounds. All 18 boundary bubble probes for the nine screen compositions converged at 303.15 and 423.15 K at a total-amine loading of 0.25. A separate PZ-only mixture with its own neutral reference also converged at both boundaries. These checks establish numerical admission. [Window changes](reaction_windows.json) · [Boundary probes](reaction_endpoint_probes.csv) · [PZ reaction declarations](pz_reaction_declarations.json) · [PZ probes](pz_reaction_probe.csv)

| Primary evidence | Measurements or correlation temperatures (K) | Use and limit |
|---|---|---|
| [Edwards et al. 1978, Eq. 7 and Table 1, pp. 967–969](https://doi.org/10.1002/aic.690240605) | R1–R3 correlations 273.15–498.15 | Water ionization and the two inorganic carbonic dissociations. Tabulated validity is for the individual correlations. The weak-electrolyte VLE framework is described through about 443 K. Neither interval extends the organic-amine evidence. |
| [Oscarson et al. 1989, Tables 3–4 and Eq. 7, pp. 124–125](https://doi.org/10.1016/0040-6031(89)87124-2) | DEA/DGA/MDEA protonation calorimetry 299.9–422.1 and direct equilibrium quotient at 298.2 | The high-T equilibrium curve follows from calorimetry and its anchor. The 325 °C title refers to extrapolation. At 423.15 K even the calorimetry is short by 1.05 K. The adopted DEA and MDEA dissociation laws have separately recorded characterization intervals of 273.15–323.15 and 278–368 K. |
| [Kim et al. 2011, Tables 6–12 and Eq. 6](https://doi.org/10.1016/j.jct.2011.06.004) | Potentiometric pKa 298.15–363.15 for MEA, MDEA, AMP, AEEA and PZ | Direct titration provides organic protonation checks up to 363.15 K. The earlier AMP replay checked the AMP column in Tables 8 and 12. The present replay preserves the donor coefficients and the adopted AMP source window from Hamborg. |
| [Hamborg and Versteeg 2009, Tables 9–10 and 16](https://doi.org/10.1021/je800897v) | AMP runs 293.12–353.22, PZ P1 runs 293.14–353.42, PZ P2 runs 293.17–353.41 | Tables 9–10 give PZ step names in reverse order from the theory text. P1 is PZH⁺ dissociation. P2 is PZH₂²⁺ dissociation. The flags use the exact measured Table 16 bounds. |
| [Ermatchkov et al. 2003, §3, Eq. 10 and Table 5](https://doi.org/10.1016/S0021-9614(03)00076-4) | PZ carbamate equilibria from NMR at 283–333 | Regression on the NMR cohort with a Debye–Hückel activity model. Extension through 423.15 K is numerical. |
| Hilliard 2008, thesis §14.3, Table 14.4-2 and App. D/F/G | Low-temperature VLE/speciation and other fitted property campaigns | Its PZ carbamate properties were inferred by joint e-NRTL regression. Hilliard's final model drops PZH₂²⁺ and treats the zwitterion with a small effective charge. The A12 explicit-ion convention is retained. [Source crosswalk](../../../../pz_scoping/chemistry.md) |
| Xu et al. 1992, pp. 260–267, and [Silkenbäumer et al. 1998, Tables 2–6](https://doi.org/10.1021/ie970925w) | Xu fitted external aqueous AMP VLE with an extended Debye–Hückel law. Silkenbäumer measures AMP VLE at 313–353, AMP/MDEA at 313 | These are solubility and inferred speciation comparisons. They do not provide a 423 K measured AMP hydrolysis law. The adopted AMP hydrolysis comparison interval is 313.15–373.15 K. |
| [Morlando et al. 2025, Tables 4–5](https://doi.org/10.1016/j.ccst.2025.100458) and [Li et al. 2013, Tables 1–2](https://doi.org/10.1016/j.egypro.2013.05.120) | Blend VLE at 413.15–423.15 and 413.15–433.15, respectively, in the replay cohorts | High-temperature bulk VLE supplies an accuracy test of the extended model. It supplies no individual reaction constants. |
| Merkley et al. 1987, Fig. 3 and Table 1, printed pp. 440–441 | Integrated absorption calorimetry through 422.04, high-T pressure 1466 kPa | The retained six rows represent three measured MDEA mass fractions and two loading conventions for each. They supply a conditional caloric test rather than independent dissociation measurements. |

The source audit contains 535 distinct solvent–temperature–reaction entries, of which 347 are inside and 188 outside the source characterization intervals. Both PZ protonation steps are inside at the 353.15 K midpoint for MDEA+PZ and CESAR1. The organic source flags for MEA R4/R5 and DEA hydrolysis retain the adopted source characterization intervals. At 403.15 K all organic reactions in the screened solvents exceed those characterization intervals, even when they were executable before this work. Inorganic R1–R3 remain within their individual source correlations in all evaluated cases. The five 433.15 K Li states use a separate diagnostic reaction declaration. [Source intervals](reaction_sources.json) · [Source extrapolation ledger](source_extrapolation.csv)

## Replayed measurement cohorts

Relative signed bias is the mean of predicted/observed − 1. AARD is the mean absolute relative deviation. The signed native-unit bias is mean predicted minus observed.

| Cohort | Converged / rows | AARD | Relative bias | Native-unit bias |
|---|---:|---:|---:|---:|
| Morlando total pressure including six unloaded bases | 44/44 | 8.4197% | +2.4638% | +12.725 kPa |
| Morlando loaded total pressure | 38/38 | 9.3193% | +3.2828% | +16.412 kPa |
| Morlando loaded pressure increment | 38/38 | 47.0821% | +29.6170% | +26.921 kPa |
| Li 140–150 °C | 15/15 | 41.8332% | +41.8332% | +397.816 kPa |
| Li 160 °C diagnostic | 5/5 | 37.5447% | +37.5447% | +498.653 kPa |
| Li pooled | 20/20 | 40.7611% | +40.7611% | +423.025 kPa |
| Merkley half-loading | 3/3 | 3.7209% | −3.1473% | +2.123 kJ/mol |
| Merkley outside-loading arm | 3/3 | 13.5717% | −13.5717% | +8.934 kJ/mol |
| Merkley pooled conventions | 6/6 | 8.6463% | −8.3595% | +5.528 kJ/mol |

Morlando's 44 high-temperature rows are pressure observations with no printed corresponding heat. The increment uses a matched model baseline, as for the source's total-pressure subtraction. The modeled CO₂ partial pressure is a separate ledger column. Li reports directly inferred CO₂ partial pressure on an alkalinity basis, converted to total-amine loading as in the retained predecessor. The Merkley endpoint alternatives are correlated by design. [Morlando replay](morlando_replay.csv) · [Li replay](li2013_replay.csv) · [Merkley replay](merkley_replay.csv) · [Evidence figure PNG](figures/fig2_unlocked_140_150C_vle_and_water_cp.png) · [Vector PDF](figures/fig2_unlocked_140_150C_vle_and_water_cp.pdf)

## Engine audit and reproducibility

The locked `epcsaft==0.1.2` wheel is from `38fba6d496b64f932c3235359f86fc4ffa7393cf` with SHA-256 `9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1`. Verification checked both the archive and installed files. No Engine temperature cap appeared. The 400 K refusal came from the previously declared water interval. The native solved-state evaluator tests the consumed component interval at [row_evaluation.cpp:1051](https://github.com/tannerpolley/epcsaft/blob/38fba6d496b64f932c3235359f86fc4ffa7393cf/engine/native/equilibrium/row_evaluation.cpp#L1051). Reaction evaluation uses each declaration's limits in [thermochemistry.cpp:30](https://github.com/tannerpolley/epcsaft/blob/38fba6d496b64f932c3235359f86fc4ffa7393cf/engine/native/properties/thermochemistry.cpp#L30). The inherited application-side charge-reference fix balances equivalents, including PZH₂²⁺. The suite's MDEA-specific vapor-support substitution initially refused CESAR1 with an unknown MDEA component. The prototype uses the generic blend assembler's declared AMP and PZ vapor support.

The native interval validator requires each polynomial's enthalpy/entropy anchor to be included in its segment. A minimal reproducer on the pinned wheel is a one-component water model with `IdealInterval(400.,500.,False,True,IdealCorrelation(IdealPolynomial([34.],400.,0.,0.),100000.))` passed via a `ThermochemistryRecord` to `epcsaft.Pure`. It raises `ideal anchor outside its correlation interval`. Making the upper segment inclusive at 400 K and the predecessor exclusive there satisfies the documented rule. This is declaration admission, and does not require an Engine issue. [Pinned validator](https://github.com/tannerpolley/epcsaft/blob/38fba6d496b64f932c3235359f86fc4ffa7393cf/engine/native/contributions/ideal.hpp#L68-L88)

Run `study.py`, `score.py`, `checks.py` and `report.py` in that order under `uv run --locked python`, with OMP and OpenBLAS each set to one thread. Every calculation script runs serially with the project Engine methods. Plotting reads the retained ledgers. The supplied Publications check exited 0 and read 154 records, 27 tables and 17 figures. [Summary with exact numbers and runtime input hashes](summary.json) · [Primary source receipts](source_receipts.json)
