# AMP calorimetry, ice liquidus and stripper screening

Adding a molecular ideal-gas heat-capacity record closes the liquid enthalpy,
equilibrium heat capacity and sensible-duty calculations for the AMP prototype.
At 30 wt% AMP the complete duty screen is **2.48 GJ/t CO₂ for A0** and
**2.86 GJ/t CO₂ for A1**. The standalone caloric refit reduces error on its
Hartono heat target and worsens the independent Morlando heat test. It also
exhibits dense-fluid descents at the two hot, high-loading corner states.
A0 is the better-supported screening endpoint in this comparison. Its Cp trend
and external heat errors still limit stripper design use.

![AMP pressure and heats](figures/fig1_amp_vle_and_heat.png)

![Heat capacity, ice liquidus and matched e-NRTL cohorts](figures/fig2_amp_cp_sle_and_enrtl.png)

## Evidence and roles

| Record | Rows and experimental basis |
|---|---|
| [Hartono 2021 heats](hartono-2021-heats.csv) | Table 14, 37 CPA202 incremental-dose heats (313/333/353 K, 3 M or 26.8 wt% AMP, α 0.20–0.94), 34 fitted in A1. All 37 were evaluated for A0 and A1. The three small-dose rows carry a lower bound on reported uncertainty. Table 7 supplies preceding loadings and endpoint pressures for the finite-dose reconstruction. Where printed small-dose increments cannot be resolved, comparison uses a 0.001 mol/mol endpoint approximation and retains the flag. |
| [Hartono 2020 total pressure](hartono-2020-hot-vle.csv) and [CO₂ partial pressure](hartono-2020-partial-vle.csv) | Tables 7–9, 53 independent total pressures at 0.9/9.0/26.8 wt% and 353–393 K, including 46 at 373/393 K and three unloaded baselines. Tables 4–6 have 109 independent partial pressures at 313–353 K. The 14 middle-column Table 6 rows use 333 K based on the text and Fig. 5c. Table 6 prints 323 K. The two Hartono campaigns have different experimental states. Hartono 2020 Fig. 8 republishes Arcis and Mehdizadeh calorimetry with e-NRTL curves. |
| [Morlando 2025 Table 2](morlando-2025-table2.csv) | 3 M AMP at 313.15/333.15/353.15 K. Three unloaded baselines and 50 loaded total pressures paired with 50 incremental CPA202 heats. Forty-four calculated CO₂ partial pressures are printed and six are suppressed due to uncertainty. The printed partial-pressure proxy is the increment in total pressure above the unloaded baseline. The score uses the same increment in modeled total pressure at each temperature. True model vapor partial pressures are retained in the CSV. Independent for A0 and A1. |
| [Mehdizadeh 2013 Fig. 6 and Arcis 2007 subset](mehdizadeh-2013-figure6.csv) | 58 differential heats of 25 wt% AMP (16/21/21 at 313.15/353.15/393.15 K), vector-digitized and checked against the [source overlay](figures/digitization_qa.png). Mehdizadeh §3 reports 2.5% experimental uncertainty. Compare at modeled incipient bubble pressure because row pressure is absent. An additional 29 Fig. 6 markers represent Arcis integral flow measurements for 30 wt% AMP at 322.5 K, over the study's 0.2–5 MPa campaign. The original study also measured 15 wt% AMP. Figure 6 lacks row pressure and the inlet loading can exceed saturation, so the 29 Arcis points remain without a matched model score. |
| [Pérez Milian liquid heat capacity](liquid-cp.csv) | *Thermophysical Properties of Aqueous Amines Solutions for CO₂ Capture Applications*, Ch. 8, Tables 8.7 and 8.11, pp. 195 and 204, 12 unloaded and 24 loaded measurements at 30.15 wt% AMP, α = 0/0.1/0.2, 293.15–353.15 K and 0.1/10/20 MPa. Expanded relative Cp uncertainty is 1%. Verified against the university repository's rendered thesis tables. Direct PDF retrieval returned an HTML access screen, so the source PDF SHA-256 is unavailable. The retained CSV has its own SHA-256. [University repository](https://uvadoc.uva.es/handle/10324/79436) |
| [Kim 2011](kim-2011-pka.csv) and [R4 comparison](pka-comparison.csv) | Table 8 has seven measured infinite-dilution molal ln K values through 363.15 K. Table 12 adds six measured protonation heats through 393.15 K. Fit A’s molal R4 law differs by at most 0.055 pKa and by 0.010 at 363.15 K. Its protonation-heat magnitude at 393.15 K is 58.4 kJ/mol, versus 52.2 measured. This limits thermal use of the extrapolated slope despite agreement in pKa. |
| [Fosbøl 2011 Table 2](../pz-fosbol-sle/fosbol_2011_sle.csv) and [Li 2012 loaded solids](loaded-solid-observations.csv) | 14 measured unloaded ice onsets and seven loaded solid observations from Han Li's *Characterization of AMP/PZ*, Table 4 in Rochelle’s 2012 Q1 report. One loaded observation at 35 °C, α 0.31 and 5.22 mol AMP/kg water is near 31.8 wt% on an unloaded basis. Li’s Fig. 1 analysis leaves the solid identity unresolved, including the proposed AMP bicarbonate assignment. |

Source provenance and dataset hashes are in [the source ledger](sources.json)
and [summary](summary.json). Mehdizadeh's pressure plots use cited data.
Yi 2024 Table 4 is a model data inventory. Its Tong and Hartono entries
refer to those campaigns. Its rejected Jane and Li and Silkenbäumer
datasets add no qualifying independent hot comparison here.

## Models and thermal basis

A0 binds the reported Fit A endpoint and adds a prototype ideal-gas AMP
record. A1 frees the carbamate segment diameter and its tied packing,
screening and Born sizes, dispersion energy, and carbamate–water interaction
from MEA donor restrictions. The shared water, CO₂ and inorganic-ion EOS and
reaction parameters remain fixed. A1 keeps Fit A’s other AMP coordinates
and measurement weights, adds 34 heat residuals scaled by printed
uncertainties, and holds out all 18 Hartono 2021 373/393 K rows. A0 used
those rows. A1 retains the separate Tong campaign. Three starts converged
to 283.901386 on 230 fitted rows, with zero replay refusals. The selected
start uses AMP coordinates from the pre-hot first-data fit and the current
fixed shared base. The other two start at and near Fit A, which previously
saw the hot rows. Their objective and parameter agreement corroborate the basin.

The [ideal-gas record](ideal-gas-cp.json) evaluates the Joback–Reid Eq. 9
group-contribution polynomial for AMP. At 298.15 K it gives 131.5 J/(mol K).
Andreeva Table F.1 gives 164.0 J/(mol K) by subtracting an estimated
gas–liquid difference from measured liquid Cp. Direct AMP gas Cp
measurements and a complete, independently reproducible AMP-specific
published polynomial remain unverified. Han Li’s 2012 Q1 report Table 20
gives CPIG/2–4 from a coupled Aspen fit and omits the constant in Eq. 14.

Unloaded Cp uses water, AMP, H₃O⁺, OH⁻ and AMPH⁺ with a charge-balanced
dilution path and the same two reaction laws. The full-model zero-CO₂ state
otherwise lacks ionic caloric completion. The comparison extends the locked
CO₂ Shomate form locally from 298 to 293.0 K for the 293.15 K loaded Cp
states. A1 continues the existing water Shomate form from 400 to 404 K and
checks the 403.15 K value against IAPWS-95 Eq. 5 and Table 1. The original
thermal dispositions remain in the output columns. A finite difference of
system enthalpy at fixed feed and pressure verifies the native equilibrium
Cp and its mass conversion. [Verification](verification.json)

A0 uses its 393.20 K reaction calculation ceiling. A1 tests 403.15 K with
the same R4 coefficients and a refitted hydrolysis law. The R4 source
stops at 353.22 K, Kim pKa at 363.15 K, and the hydrolysis source at 373.15 K.
The AMP parameter applicability records also warn beyond 353.15 and
393.15 K. The 403.15 K cases are executable extrapolations. For Cp at
293.15 K and the ice boundary below 273 K, the reaction window widens
locally with unchanged coefficients.

Ice onsets reuse the sibling's 100 kPa pure-water anchor at 273.15 K and
6.01 kJ/mol constant fusion enthalpy. The sibling’s IAPWS-based approximation
gives 0.89 K MAE for A0 and 1.54 K for A1 over all 14 onsets. The seven
loaded-solid observations lack a verified solid law. The fluid trial set
does not characterize precipitation.

## Matched experimental cohorts

AARD is the average absolute relative deviation from the observed value.
Published e-NRTL scores apply to each paper’s model and the named source
cohort. Some of those measurements were used to calibrate e-NRTL.

| Cohort | Rows | A0 | A1 | Hartono e-NRTL (2020) | Yi e-NRTL (2024) | Morlando e-NRTL (2025) |
|---|---:|---:|---:|---:|---:|---:|
| Hartono 2020 total pressure | 53 | 10.9% | 10.6% | 14.5% | 16.1% | 12.9% |
| Hartono 2020 CO₂ partial pressure | 109 | 28.4% | 41.8% | 27.1% | 23.7% | 20.7% |
| Tong 2012 total pressure | 45 | 10.3% | 15.7% | | 8.0% | 8.4% |
| Hartono 2021 total pressure | 65 | 10.6% | 14.3% | | | 10.0% |
| Hartono 2021 hot subset | 18 | 6.8% | 16.9% | | | |
| Morlando 2025 total pressure | 50 | 14.2% | 17.4% | | | 12.1% |
| Morlando 2025 total-pressure increment | 44 | 25.7% | 39.8% | | | |
| Morlando 2025 incremental heat | 50 | 17.0% | 31.0% | | | 11.5% |
| Hartono 2021 incremental heat | 37 | 26.8% | 17.7% | | | |
| Mehdizadeh heat, approximate pressure match | 58 | 42.3% | 51.1% | | | |
| Pérez Milian Cp, unloaded | 12 | 5.6% | 8.8% | | | |
| Pérez Milian Cp, loaded | 24 | 5.8% | 8.5% | | | |

The Hartono 2020 matched 53-row cohort includes seven observations at 353 K.
Over the 46 measurements at 373–393 K the total-pressure AARD is 10.5%
for A0 and 11.3% for A1. Yi’s published pooled values are 12.1% total
pressure, 18.9% partial pressure and 6.5% heat. Its heat comparison used
Kim and Arcis. Morlando reports 10.4% pooled total pressure, 12.9% for
Hartono 2020 and 11.5% heat for the matched Morlando experimental cohort.
Hartono 2020 partial-pressure MAE is 0.79 kPa in A0 and 1.18 kPa in A1.

The two 3 M calorimeter series differ by more than their printed uncertainties
at overlapping states. Figure 1 shows experimental increments and model
differential curves. The tabulated Hartono and Morlando scores use model
finite-dose increments. A1 improves the 34 fitted Hartono heats from 27.0%
to 17.3% AARD. It worsens Morlando’s 50 held-out heats and Ciftja’s 57
fitted carbamate ratios (23.4% to 34.8%). The AMP-carbamate dispersion
energy, AMPH⁺ diameter and hydrolysis intercept settle at their declared
bounds. At 0.1 MPa the models generally predict falling Cp with temperature
while the measurements rise.

## Envelope, phase screen and duty

The process grid crosses 20, 26.8, 30 and 35 wt% AMP with α =
0.05/0.20/0.35/0.50/0.65 at 303.15/313.15/333.15/353.15/373.15/393.15 K
and, for A1, 403.15 K. All 120 A0 and 140 A1 cases have bubble pressure,
liquid enthalpy, differential absorption heat and Cp. The liquid pressure
is the greater of 1 bar or 1.05 times the bubble pressure. The finite
trial set crosses 20 and 35 wt%, α = 0.05/0.35/0.65 and 303.15, 353.15,
393.15 K, plus 403.15 K for A1. Each parent uses ten native dense
liquid or neutral vapor trials. A0 has 18/18 complete screens with no
resolved descent. A1 has 24/24 complete, 22 with no resolved descent and
two with a resolved dense split at 35 wt%, α = 0.65. At 393.15 and
403.15 K, respectively, the strongest normalized split reductions are
−2.04×10⁻⁵ and −5.22×10⁻³ against estimated errors of 2.33×10⁻⁹ and
2.26×10⁻⁹. These are model instability witnesses at finite test states.

The duty calculation sets rich loading at 313.15 K and 5 kPa CO₂ partial
pressure and lean loading at 393.15 K and 10 kPa CO₂. It integrates
desorption between those loadings at a common liquid pressure, uses
the rich-end H₂O/CO₂ vapor ratio and pure-water latent heat, and evaluates
sensible heat at mid-loading and mid-temperature with a 10 K exchanger
approach. The estimate omits column pressure constraints, reflux and heat losses.

| 30 wt% AMP, GJ/t CO₂ | A0 | A1 |
|---|---:|---:|
| Desorption | 1.58 | 1.39 |
| Water vaporization | 0.27 | 0.65 |
| Sensible | 0.63 | 0.82 |
| Total | **2.48** | **2.86** |

Across 20–35 wt%, A0 sensible duty is 0.57–0.83 GJ/t and total is
2.42–2.69 GJ/t. For A1 the respective ranges are 0.80–0.95 and 2.81–3.00
GJ/t. At 30 wt% the rich/lean loading pairs are 0.507/0.072 and 0.439/0.099.
The lower swing and higher water/CO₂ vapor ratio drive the A1 duty increase.
Shifting only the AMP ideal-gas Cp up by the 32.5 J/(mol K) between the
two room-temperature estimates illustrates a 0.017/0.022 GJ/t change in
sensible duty for A0/A1 at 30 wt%. The offset leaves uncertainty in
the temperature slope and the liquid excess Cp.

## Reproduce

From the repository root on the locked environment, run [study.py](study.py),
[evaluate.py](evaluate.py), [summarize.py](summarize.py) and [plot.py](plot.py)
in that order with OMP and OpenBLAS threads set to one. Regression uses
three Engine workers. Script arguments 1, 2 or 3 rerun individual starts.
The digitization uses page 6 from Zotero attachment N6YDZ8WN. Render it with
pdftocairo in SVG format and pdftoppm at 150 DPI in PNG format. Pass the SVG
to [digitize.py](digitize.py) and the PNG as the --page argument to [plot.py](plot.py).
Numerical checkpoints and the display-check exit code are in [verification.json](verification.json).

- [Summary and multi-start costs](summary.json), [A1 endpoint index](selection.json) and [changed coordinates](parameter-changes.json)
- [A0 envelope](A0-envelope.csv) and [A1 envelope](A1-envelope.csv), [A0 duty](A0-duty.csv) and [A1 duty](A1-duty.csv)
- [A0 phase trials](A0-phase.json.gz) and [A1 phase trials](A1-phase.json.gz), [A0 ice](A0-ice.csv) and [A1 ice](A1-ice.csv)
- [A0 liquid Cp](A0-liquid-cp.csv) and [A1 liquid Cp](A1-liquid-cp.csv), [A0 Morlando](A0-morlando.csv) and [A1 Morlando](A1-morlando.csv)
- [Pressure and heat PDF](figures/fig1_amp_vle_and_heat.pdf) and [Cp, liquidus and benchmark PDF](figures/fig2_amp_cp_sle_and_enrtl.pdf)
