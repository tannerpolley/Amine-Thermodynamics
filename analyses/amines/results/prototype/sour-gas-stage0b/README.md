# Stage 0b. H₂S solubility in aqueous MDEA on frozen Paper 1 Fit A

**No-Go on measured total pressure.** After calibrating the two water interactions, the salt-selected HS⁻ model gives **51.5% ARD** on the 20 experimental rows against the **45.0%** gate. It underpredicts all 20 pressures. ARD is **38.5% at 18.7 wt% MDEA** and **64.5% at 48.8 wt%**. All 20 probe states and all 50 sweep states solved, and H₂S partial pressure increased in every adjacent loading and temperature comparison. The experimental partial-pressure gate remains undecided. [Issue #453](https://github.com/tannerpolley/Amine-Thermodynamics/issues/453)

| Frozen-amine prediction | Kuranov total ARD (%) | Kamps total ARD (%) | Pooled total ARD (%) | Pooled H₂S partial ARD lower bound (%) |
|---|---:|---:|---:|---:|
| Stage 0 replay | 189.4 | 256.0 | 222.7 | 209.0 |
| B1. Calibrated water–H₂S, Stage 0 HS⁻ | 75.9 | 145.9 | 110.9 | 92.4 |
| B2. B1 binary, spherical HS⁻, water–HS⁻ coefficient zero | 47.7 | 119.0 | 83.3 | 67.6 |
| B3. Wangler salt surrogate, HS⁻ segment count 1 | 129.0 | 267.0 | 198.0 | 184.7 |
| **B3. Wangler salt surrogate, HS⁻ segment count 1.6686** | **38.5** | **64.5** | **51.5** | **0.0** |

Each prediction holds water, MDEA, MDEAH⁺, H₃O⁺, OH⁻, the Fit A reactions and existing pair coefficients fixed. Both H₂S–MDEA and MDEAH⁺–HS⁻ dispersion corrections are zero. The seven-species liquid, three-neutral vapor and H₂S dissociation law come from Stage 0. Each stock supplies ten measured bubble pressures. Total ARD is 100 × mean(|1 − Ppred/Pexp|). Since the measured total bounds the experimental H₂S partial pressure from above, 100 × mean(max(0, pH₂S,pred/Pexp − 1)) bounds the partial-pressure ARD from below. B3's zero bound puts no upper limit on that error. The experiment-by-experiment signed errors, partial pressures, sulfur partition, density, residual and balance checks are in [results.csv](results.csv). [Stage 0 declaration and probe](../sour-gas-stage0/README.md)

## Water–H₂S calibration

Kuranov Table 1 gives nine **primary total-pressure measurements** at 313.15–313.18 K, covering 0.3340–1.7194 mol H₂S/kg water. The printed pressure column is 10 times the pressure in MPa. Kamps Table 5 gives a **published Henry-law correlation** on the neutral-solute molality basis at the vapor pressure of pure water. Its H₂S row gives ln(H/[MPa kg mol⁻¹]) = 340.305 − 13236.8/T − 55.0551 ln(T) + 0.0595651 T, with T in K, valid at 273–423 K. Five evaluations from 313.15 to 393.15 K supply temperature information. Kuranov Table 5 gives the same H₂S coefficients. Lee and Mather (1977), the independent water measurements cited by Kuranov and by Wangler Fig. 4, had no local source table in the project shelf, Zotero holdings or packet search. [Transcription, PDF hashes and locators](h2o_h2s_binary_data.csv) · [Kuranov p. 1960, Table 1 and p. 1962, Table 5](https://doi.org/10.1021/ie950538r) · [Kamps p. 698, Table 5](https://doi.org/10.1021/ie000441r) · [Lee and Mather](https://doi.org/10.1002/bbpc.19770811029)

The fit uses Fit A water and the Wangler/Nasrifar nonassociating H₂S with m = 1.6686, σ = 3.0349 Å and u/k = 229 K. The Engine solves the neutral binary bubble point and evaluates its analytic infinite-dilution Henry constant. Multiplying the mole-fraction Henry constant by the water molar mass gives the molality-scale constant. The CSV includes the pure-water saturation pressure used at each temperature (IAPWS-IF97, region 4). Each property contributes its mean squared log residual to the objective. Adding water ionization and H₂S dissociation after B3 calibration lowers the nine calculated binary pressures by 0.09–0.11%. [Wangler pp. 19–20, Tables 4–6](https://doi.org/10.1016/j.fluid.2017.12.033) · [IAPWS-IF97](https://iapws.org/relguide/IF97-Rev.html)

| Water–H₂S k(T), Tᵣ = 353.15 K | Coefficient at Tᵣ | Temperature coefficient | Binary total-P AARD (%) | Henry AARD (%) |
|---|---:|---:|---:|---:|
| Constant | −0.03623 | | 4.66 | 9.43 |
| **Linear in T − Tᵣ** | **−0.03274** | **+0.0001353 K⁻¹** | **3.66** | **2.05** |
| Linear in 1/T − 1/Tᵣ | −0.03241 | −15.99 K | 3.70 | 2.43 |

The constant coefficient leaves Henry errors of +12.4% at 313 K and −15.2% at 393 K. The selected linear law reduces those errors to +7.3% and −0.1%. Both two-parameter forms give similar binary pressures. The linear fit's conditional standard errors are 0.00069 for the intercept and 0.000019 K⁻¹ for the slope, from local curvature and residual scatter. The five Henry values share one correlation, and the finite-concentration measurements cover one isotherm. Parameter uncertainty across other binary isotherms remains unmeasured.

At the original zero water–H₂S coefficient, only six of the nine binary bubbles return pressures. A concentration continuation at 313.15 K reaches 4.71 MPa at 1.075 mol/kg. At 1.10 mol/kg, the Engine refuses the sole stable density root at 28,541 mol/m³ beyond the negative-slope sample at 5,501 mol/m³. Two richer experimental rows stall and one gives a vapor-root refusal. The uncalibrated binary has no nine-row AARD. All three fitted binary laws close all nine rows. [Per-row fits, refusals and continuation](parameters_and_calibration.json)

## HS⁻ calibration against Wangler's salt curves

The local Zotero SQLite catalog, storage text, paper shelf, MEA data and Engine packets yielded **no primary Na₂S or NaHS water-activity, osmotic, boiling- or freezing-point table**. Laliberté (2009), Tables 74 and 89, cover density and heat capacity. Wangler p. 21, Figs. 8–9, contains published DH-only model lines and separately plotted experimental symbols. B3 uses only the lines. The experiment sources listed by Wangler on p. 26 are listed below.

- Fig. 8, ref. 57. K. Pöschl, *Landolt-Börnstein. Zahlenwerte und Funktionen aus Physik, Chemie, Astronomie, Geophysik und Technik*, 6th ed., Band IV Technik, Teil 3, *Elektrotechnik – Lichttechnik – Röntgentechnik*, E. Schmidt (ed.), Springer, 1957, cited in *Ber. Bunsen-Ges.* **62** (1958), p. 491. Wangler gives this bibliographic entry without a Na₂S measurement table locator. The underlying experimental table remains unidentified. [Wangler p. 26, ref. 57](https://doi.org/10.1016/j.fluid.2017.12.033)
- Fig. 9, ref. 58. M. Bialik, P. Sedin and H. Theliander, “Boiling Point Rise Calculations in Sodium Salt Solutions,” *Ind. Eng. Chem. Res.* **47** (2008), 1283–1287. The publisher lists supporting tables comparing experimental and calculated single-salt boiling-point rises. [Bialik article and supporting information](https://doi.org/10.1021/ie070564c)

The input records 9 freezing and 11 boiling curve samples. In the original 300-dpi embedded JPEGs from PDF page 7, object 187 (842 × 530) maps x = 125…719 pixels to 0…1 mol/kg and y = 394…18 to 0…8 K. Object 188 (950 × 587) maps x = 132…713 to 0…1 mol/kg and y = 458…29 to 0…3 K. Pixel coordinates start at the upper left. At the recorded columns the median dark-line pixel was selected between experimental symbols and checked on overlays. One vertical pixel represents 0.021 K or 0.007 K, respectively. The resulting samples span 0.076–1.024 and 0.155–1.198 mol Na₂S/kg initial water. Multiple samples of a plotted line constrain curve shape and carry no independent experimental precision. [Source pixels, ΔT, equilibrium temperatures and activity targets](wangler_surrogate.csv) · [Wangler §6.1.3, Eq. 36 and Figs. 8–9](https://doi.org/10.1016/j.fluid.2017.12.033)

At 101325 Pa the conversion is ln(a_w) = (g_other − g_liquid) Mwater/(RT), with specific Gibbs energies in J/kg. For freezing, T = 273.15 K − ΔT and the other phase is ice Ih. For boiling, T = Tₛₐₜ(101325 Pa) + ΔT and the other phase is water vapor. The input conversion used `iapws==1.5.5`, IAPWS-95 liquid and IAPWS-06 ice for freezing, IF97 regions 1 and 2 for boiling, and Mwater = 0.018015268 kg/mol. The freezing points at 266–273 K extrapolate the frozen Engine candidate model below 293.15 K. The boiling targets end near 376 K, below the hottest MDEA probe. [IAPWS ice Ih](https://iapws.org/technical-guidance/release/Ice-2009) · [IAPWS-95](https://iapws.org/technical-guidance/release/IAPWS-95)

On the Fit A base one mole of initially added Na₂S consumes one mole of water and produces 2 Na⁺ + HS⁻ + OH⁻. The salt fits use the retained sodium-salts Na⁺ record, its fitted sodium–water law and its Held Na⁺–OH⁻ coefficient of 0.649. Fit A supplies water and OH⁻. The new Na⁺–HS⁻ coefficient is zero. The target for each point is the log water activity. Each figure contributes its mean squared relative error in log activity, equivalent to relative osmotic-coefficient error at fixed composition. All prediction arms use dpack = 0.88σ and dDH = dBorn = σ for HS⁻. [Salt declaration](../../../salt.py) · [Sodium fit](../../move/salt/sodium-salts/fit/summary.json.gz)

| HS⁻ segment count | Water–HS⁻ k at 353.15 K | Slope (K⁻¹) | Freezing curve AARD (%) | Boiling curve AARD (%) | All salt points (%) |
|---|---:|---:|---:|---:|---:|
| 1 | −0.5112 | −0.006681 | 1.58 | 5.80 | 3.90 |
| **1.6686** | **+0.4717** | **−0.000017** | **1.45** | **5.39** | **3.62** |

The lower salt objective selects m = 1.6686 independently of MDEA performance. Starting either fit on both sides of zero and at the transferred Wangler slope reproduces its reported AARD. The two segment counts give similar salt errors but give markedly different MDEA pressure errors. The spherical branch overpredicts 19 of 20 pressures and gives 198.0% ARD. The selected branch underpredicts all 20 and gives 51.5% ARD. Water activity on these salt curves provides weak discrimination between HS⁻ representations for transfer to concentrated MDEA. Bülow Table 2 gives the spherical HS⁻ parameters used for B2. [Bülow pp. 6331–6332, Table 2 and binary parameter discussion](https://doi.org/10.1021/acs.iecr.1c00176)

## Pressure diagnosis and gate

For the selected B3, the concentrated Kamps stock has larger errors at both shared nominal temperatures. At 313 K, the Kuranov and Kamps ARDs are 52.4% and 83.3%. At 393 K they are 26.4% and 46.5%. The stocks also differ in experimental source and loading coverage, so this comparison cannot isolate a causal concentration effect. Median predicted fractions of sulfur as HS⁻ are 76% and 88% for the dilute and concentrated stocks.

| Diagnostic on the selected B3 | Kuranov ARD (%) | Kamps ARD (%) | Total ARD (%) |
|---|---:|---:|---:|
| MDEAH⁺–HS⁻ k = −0.04487, copied from Fit A's bicarbonate pair | 40.2 | 66.5 | 53.4 |
| MDEAH⁺–HS⁻ k = +0.5 | 24.7 | 31.5 | 28.1 |
| MDEAH⁺–HS⁻ k = +1.0 | 44.0 | 39.1 | 41.5 |
| dBorn = 0.5σ, water–HS⁻ law fixed, cross k = 0 | 33.6 | 44.1 | 38.8 |
| dBorn = 0.75σ, water–HS⁻ law fixed, cross k = 0 | 36.9 | 58.4 | 47.7 |
| dBorn = 0.75σ, water–HS⁻ re-anchored to salt, cross k = 0 | 27.8 | 43.5 | 35.6 |
| dBorn = 1.25σ, water–HS⁻ re-anchored to salt, cross k = 0 | 44.1 | 72.3 | 58.2 |

A single positive cross-ion correction is sufficient to bring total-pressure ARD below 45% on these rows. At k = +0.5, median HS⁻ fractions fall to 66% and 71%, respectively, leaving more volatile H₂S. A smaller Born diameter with zero cross correction can also clear the gate. Re-anchoring at dBorn = 0.75σ changes the salt AARD only from 3.62% to 3.65%. The pressure data therefore leave the need for an amine interaction unresolved. The released-diameter and cross-ion values were inspected on the probe and have diagnostic status only. Neither a cross-ion parameter nor a revised ion diameter is adopted. [All sensitivities and source breakdowns](summary.json)

| Selected B3 check | Passed | Missed | Unavailable |
|---|---:|---:|---:|
| Experimental bubble states | 20 | 0 | 0 |
| Loading/temperature sweep states | 50 | 0 | 0 |
| Adjacent loading increases in H₂S partial pressure | 40 | 0 | 0 |
| Adjacent temperature increases in H₂S partial pressure | 40 | 0 | 0 |

Every prediction and diagnostic solved all 20 experimental rows at the requested residual tolerance. For selected B3 the smallest positive H₂S pressure steps are 1.71 kPa along loading and 0.64 kPa along temperature. The selected probe and sweep pressures stay below 2.65 MPa. Sulfur, amine and charge close at working precision. These are bubble-branch calculations. Global phase stability and experimental partial-pressure ARD remain unresolved.

## Reproduction

Run from the repository root.

```bash
AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1 uv run --locked python analyses/amines/results/prototype/sour-gas-stage0b/run.py
AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1 uv run --locked pytest -q
```

The script uses the locked Engine 0.1.2 wheel at commit `38fba6d4`, checks the Fit A archive hash, and reuses the [Stage 0 measurements and sweep](../sour-gas-stage0/run.py). The two CSV input files retain source hashes and exact locators. The run writes the [calibrations](parameters_and_calibration.json), [case results](results.csv) and [gate summary](summary.json). Compilation of reactive bubble problems and their equilibrium solves dominate the computation. The sweep runs on the selected B3 arm and scalar binary models are reused at repeated temperatures.
