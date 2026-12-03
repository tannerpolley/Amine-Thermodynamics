# H₂S partial pressure above aqueous MEA and DEA

Frozen Paper 1 Fit A plus the Stage 0b sulfide base underpredicts H₂S partial pressure in **123 of 123 MEA** and **147 of 148 DEA** measurements within the three reaction correlations' declared temperature ranges. Mean absolute relative deviations (ARD) are **75.6% for MEA** and **85.2% for DEA**. Holding the analytical loading fixed, the homogeneous aqueous model therefore generally predicts too little H₂S in the vapor. Four of six stability checks also find a competing liquid at lower Gibbs energy. These pressures describe the single-aqueous-liquid bubble branch. [Issue #453](https://github.com/tannerpolley/Amine-Thermodynamics/issues/453)

## Pressure comparison

Each entry gives **ARD / signed bias in percent**, with equal weight per observation. ARD is 100 × mean(|1 − predicted/observed|) and signed bias is 100 × mean(predicted/observed − 1). MEA and DEA observations are H₂S partial pressures. The predicted quantity is the vapor mole fraction of H₂S times total bubble pressure. B3 is an out-of-sample prediction with zero fitted amine–sulfide parameters. The two Stage 3 sensitivities are diagnostics. [Bülow et al., Eq. 28](https://doi.org/10.1021/acs.iecr.1c00176)

| Amine and measured pressure | Source | Scored / tabulated | B3 prediction | S1 transfer¹ | #450 PAS′ |
|---|---|---:|---:|---:|---:|
| MEA, H₂S partial | Lee 1974 | 58 / 58 | 79.2 / −79.2 | 56.4 / −38.9 | 51.6 / −49.7 |
| MEA, H₂S partial | Lawson 1976 | 65 / 67 | 72.4 / −72.4 | 54.2 / −52.4 | 42.0 / −38.8 |
| **MEA pooled** | | **123 / 125** | **75.6 / −75.6** | **55.2 / −46.0** | **46.5 / −43.9** |
| DEA, H₂S partial | Lal 1985 | 33 / 33 | 69.3 / −69.1 | 61.5 / −60.9 | — |
| DEA, H₂S partial | Lawson 1976 | 115 / 118 | 89.8 / −89.8 | 61.1 / −43.5 | — |
| **DEA pooled** | | **148 / 151** | **85.2 / −85.2** | **61.2 / −47.4** | — |
| MDEA, total | Kuranov 1996 | 71 / 71 | 45.9 / −45.9 | 32.1 / −4.4 | — |
| MDEA, total | Kamps 2001 | 26 / 26 | 66.6 / −66.6 | 28.9 / +0.4 | — |
| MDEA, total | Both | 97 / 97 | 51.5 / −51.5 | 31.3 / −3.1 | — |
| MDEA, H₂S partial | Jou 1982 | 153 / 153 | 52.2 / −47.8 | 60.7 / +1.5 | — |

¹ MDEA rows reproduce Stage 1. Its S1 coefficient was fitted on Kuranov and Kamps, then held fixed for Jou. Stage 3 transfers that coefficient, +1.000, separately to MEAH⁺–HS⁻ and DEAH⁺–HS⁻. The three amines have different experimental cohorts and the total-pressure comparison includes solvent vapor. [Stage 1 results](../sour-gas-stage1/README.md)

**Five high-temperature Lawson observations** fall outside a reaction's stored validity window. For two 15.2 wt% MEA observations at 413.15 K, R5 ends at 393.15 K and the H₂S law ends at 413 K. For three 25 wt% DEA observations at 422.04 K, the H₂S law ends at 413 K. The Engine returned a reaction-reference refusal before iteration for each. A separate evaluation extended only the affected temperature ceiling to the measured temperature and kept all polynomial coefficients, stoichiometry and reference pressures. The all-row comparison below includes those five extrapolations. Both the refusals and the extrapolated pressures have their own rows. [Results by measurement](results.csv)

| All measured rows including range extrapolations | Rows | B3 ARD / bias | S1 transfer ARD / bias | PAS′ ARD / bias |
|---|---:|---:|---:|---:|
| MEA, Lee + Lawson | 125 | 75.3 / −75.3 | 55.1 / −46.0 | 45.9 / −43.3 |
| DEA, Lawson + Lal | 151 | 85.0 / −84.9 | 60.6 / −46.8 | — |

The B3 error grows with stock concentration in both Lawson series. At 15.2 and 30 wt% MEA the ARDs are 67.4% and 94.6%. At 25, 50 and 54.5 wt% DEA they are 88.7%, 99.4% and 99.7%, with only eight and three observations in the two richest stocks. Lee's 2.5 and 5.0 N MEA stocks give 70.8% and 92.0%. Individual concentration, temperature, loading-band and stock/isotherm scores and their denominators are retained for each arm. [Grouped scores](summary.json)

**Direction of the ion-pair effect.** S1 raises the predicted pressure on 120/123 MEA observations (median S1/B3 ratio 1.84) and 148/148 DEA observations (median 2.67). On the MDEA Jou partial-pressure data the median is 1.45, with 149/153 pressures increasing. The upward pressure shift reduces ARD for the two Stage 3 cohorts, while worsening it for Jou. The model backgrounds differ. At 313.15 K, MEAH⁺, DEAH⁺ and MDEAH⁺ have Born diameters of 5.011, 2.948 and 3.596 Å and cation–water dispersion coefficients of −0.246, −0.100 and −0.324. The comparison varies only the cation–HS⁻ coefficient within each amine. It cannot attribute the different response magnitudes separately to diameter, hydration, concentration or temperature coverage. [Frozen MEA](../../move/mea/reported/fit/A.json.gz) · [Frozen DEA](../../move/dea/reported/fit/A.json.gz) · [Frozen MDEA](../../move/mdea/reported/fit/A.json.gz)

**MEA parameter sensitivity.** With both amine–sulfide coefficients still zero, #450 PAS′ raises all 123 in-range pressures, by a median factor of 2.21, and reduces pooled ARD by 29.1 percentage points. This is an effect of changing the MEA endpoint alone. The selected 11 coordinates are expanded onto all coupled targets by the existing #450 replay helper. The reconstructed full CO₂ model reproduces all six selected Dugas PAS′ pressures at the published whole-Pa precision. The H₂S comparison uses the corresponding seven-species projection. [#450 inputs and Dugas results](../mea-loading-error/README.md) · [Coupled-coordinate expansion](../low-hanging-checks/run.py)

## Measurements and basis

The [transcription](mea_dea_h2s_data.csv) has one row per printed single-H₂S observation with Zotero parent, attachment, PDF SHA-256, printed page, table, column, row, temperature, stock, loading and partial pressure in the source units. All six table pages were visually checked against rendered Zotero PDFs. Liquid loading is analytical mol H₂S per mol amine. None of these single-gas tables marks a row as a separate liquid H₂S phase.

| Paper, page and table | Stock before acid loading | H₂S pressure | Rows | Zotero parent / PDF attachment |
|---|---|---|---:|---|
| Lee, Otto & Mather 1974, p. 804, Table 3 | 2.5, 5.0 N MEA | psia | 35 + 23 | SQQGVRZF / BMCFU675 |
| Lawson & Garst 1976, p. 22, Table I | 25 wt% DEA | mmHg | 107 | J29KBK2B / APKXH9KU |
| Lawson & Garst 1976, p. 27, Table IV | 15.2 wt% MEA | mmHg | 55 | J29KBK2B / APKXH9KU |
| Lawson & Garst 1976, p. 28, Table VII, H₂S-only block | 30 wt% MEA | mmHg | 12 | J29KBK2B / APKXH9KU |
| Lawson & Garst 1976, p. 29, Table VIII, H₂S-only block | 50 wt% DEA, **54.5 wt% at 140 °F** (footnote a) | mmHg | 8 + 3 | J29KBK2B / APKXH9KU |
| Lal, Otto & Mather 1985, p. 682, Table 3 | 2.0 kmol/m³ DEA | kPa | 33 | W6TH3JLM / DLWH72DT |

Lee used vapor recirculation and estimated the solubility data accurate to ±2–3%. Lee's Table 2 contains single-gas CO₂. Lawson used methane as pressurant and calculated acid-gas partial pressures from vapor analyses. The authors report greater scatter below 20 mmHg and poorer reproducibility above 200 °F. Lawson Tables III and VI and parts of VII and VIII contain mixed CO₂ + H₂S. Lal used a nitrogen sweep and corrected for solvent vapor. Lal estimates ±15% in partial pressure above 0.05 kPa, increasing at lower pressures. Its Tables 4 and 5 are mixed-gas measurements. Row-specific carrier-gas pressures are unavailable in these tables. The model vapor contains H₂S, water and neutral amine. [Lee pp. 803–805](https://doi.org/10.1002/cjce.5450520617) · [Lawson pp. 21–29](https://doi.org/10.1021/je60068a010) · [Lal pp. 681–685](https://doi.org/10.1002/cjce.5450630423)

For the monoprotic amines, Lee's normalities and Lal's kmol/m³ are numerically mol/L. Neither source supplies a stock density or preparation temperature. The Stage 1 stock conversion solves for the analytical molality giving the reported amine molarity in the **unloaded neutral Fit A liquid at 298.15 K and 101325 Pa**. The same analytical feed is used for all arms. Lawson explicitly gives unloaded-amine mass percent, which converts directly to mol amine/kg water. [Stage 1 stock convention](../sour-gas-stage1/run.py)

| Stock | Neutral density (kg/m³) | Molality at 298.15 K (mol/kg water) | Molality at 295 K |
|---|---:|---:|---:|
| 2.5 N MEA | 1004.1 | 2.936 | 2.933 |
| 5.0 N MEA | 1010.0 | 7.097 | 7.085 |
| 2.0 kmol/m³ DEA | 1028.3 | 2.445 | 2.442 |

Both stock preparation temperatures lie below the inherited 313.15 K working range. Recalculating all 91 molarity-based pressures at the alternate stock preparation temperature changes each stock's B3 ARD by less than 0.03 percentage points. [Density conversion and sensitivity results](summary.json)

## Model and physical checks

The active species are H₂O, neutral amine, H₂S, protonated amine, HS⁻, H₃O⁺ and OH⁻. The liquid reactions are R1, amine dissociation (MEA R5 or DEA-dissociation), and first H₂S dissociation. Each reaction keeps its reference basis. The imported H₂S reaction uses raw mole-fraction infinite dilution at 100 kPa. The neutral reference has equal total positive and negative charge. The code compares the Engine's bound parameter document to the endpoint for every original component, pair, association site and edge, correlation and model setting, including the Born and dielectric terms. It verifies the retained reactions' active stoichiometry, polynomial coefficients, temperature windows, source basis and pressure. [Model construction and assertions](run.py)

B3 uses the reviewed Stage 0b salt fit with HS⁻ segment count 1.6686, σ = 3.0349 Å, packing diameter 0.88σ, and Debye–Hückel and Born diameters equal to σ. From 353.15 K the water–H₂S coefficient is −0.03274374 with slope +0.000135256 K⁻¹ and the water–HS⁻ coefficient is +0.47175026 with slope −0.0000165414 K⁻¹. The calculation reads the stored coefficients at full precision. Both neutral amine–H₂S and amineH⁺–HS⁻ coefficients are zero in B3. [Stage 0b calibration](../sour-gas-stage0b/parameters_and_calibration.json)

| Check | Passed | Missed | Unavailable |
|---|---:|---:|---:|
| B3 experiment bubbles, declared ranges | 271 | 0 | 5 |
| S1-transfer experiment bubbles, declared ranges | 271 | 0 | 5 |
| PAS′ MEA experiment bubbles, declared ranges | 123 | 0 | 2 |
| Supplemental temperature extrapolations, B3 / S1 / PAS′ | 5 / 5 / 2 | 0 | 0 |
| Alternate stock preparation, B3 | 91 | 0 | 0 |
| 30 wt% B3 bubble sweep, 25 states per amine | 50 | 0 | 0 |
| Adjacent loading / temperature increases in H₂S partial pressure | 40 / 40 | 0 | 0 |
| Additional-liquid stability spot checks | 2 | 4 | 0 |
| Dugas PAS′ CO₂ pressure replay | 6 | 0 | 0 |

All returned bubble pressures met the Engine's scaled row tolerance and had vapor density branches connected to the dilute gas. The sweeps span 313.15, 333.15, 353.15, 373.15 and 393.15 K at loadings 0.2, 0.4, 0.6, 0.8 and 1.0. The smallest upward loading step is 168 Pa for MEA and 118 Pa for DEA. The smallest upward temperature step is 95 Pa for MEA and 119 Pa for DEA. [Row residuals, balances and densities](results.csv)

At each spot the native stability test starts from the reacted liquid at its B3 bubble pressure and searches for an additional liquid using five seeds. The four resolved descents have positive donor capacity, a finite split with negative Gibbs-energy change, and trial densities of 24.7–32.2 kmol/m³. Within this model the homogeneous liquid is unstable at those four states. These searches do not establish the observed phase state of any experiment or locate a coexistence boundary. Stage 1's 18 MDEA checks were on S1 at different compositions. [Native trial compositions and energies](summary.json) · [MDEA spot checks](../sour-gas-stage1/README.md)

| 30 wt% amine | T (K) | Loading | Bubble pressure (kPa) | Minimum TPD/RT | Additional liquid |
|---|---:|---:|---:|---:|---|
| MEA | 313.15 | 0.2 | 6.79 | −0.1943 | Resolved descent |
| MEA | 353.15 | 0.6 | 57.38 | −0.0126 | Resolved descent |
| MEA | 393.15 | 1.0 | 750.05 | 0 within numerical resolution | No resolved descent |
| DEA | 313.15 | 0.2 | 6.90 | −0.1003 | Resolved descent |
| DEA | 353.15 | 0.6 | 52.10 | −0.0163 | Resolved descent |
| DEA | 393.15 | 1.0 | 611.79 | 0 within numerical resolution | No resolved descent |

The verified shelf gives **no matched explicit-ion ePC-SAFT score** for these MEA or DEA H₂S rows. Nasrifar & Tafazzol do publish H₂S partial-pressure curves for 15.3 wt% MEA and 25 wt% DEA using ideal liquid speciation followed by molecular PC-SAFT phase equilibrium. Their figures supply relevant prior predictions under a different thermodynamic model. Wangler §6.2.2/Table 12, Cleeton §3 and Bülow's MDEA results address tertiary MDEA. [Nasrifar & Tafazzol §6, Figs. 12b and 14b](https://doi.org/10.1021/ie901181n) · [Wangler](https://doi.org/10.1016/j.fluid.2017.12.033) · [Cleeton](https://doi.org/10.1016/j.fluid.2019.112453) · [Bülow](https://doi.org/10.1021/acs.iecr.1c00176)

## Reproduce

From the repository root, the command below regenerates the [pressure ledger](results.csv) and [scores and diagnostics](summary.json) from the [source transcription](mea_dea_h2s_data.csv) and retained endpoints. The locked wheel is epcsaft 0.1.2, commit 38fba6d4. The summary records the full wheel and both Fit A SHA-256 hashes.

```bash
AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1 uv run --locked python analyses/amines/results/prototype/sour-gas-stage3/run.py
```
