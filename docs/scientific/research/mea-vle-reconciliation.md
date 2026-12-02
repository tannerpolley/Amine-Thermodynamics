# CO₂ partial pressure over 30 wt% MEA: which data sets agree

Research note for [#450](https://github.com/tannerpolley/Amine-Thermodynamics/issues/450), 1 December 2026. Basis: nominal 30 wt% (7 m) unloaded MEA, loading α in mol CO₂/mol MEA, CO₂ partial pressure p in Pa.

## Result

No single data set or measurement method is uniformly high or low. Over the windows compared here, median pressure differences between the groups correspond to loading shifts of about 0.01–0.05 mol CO₂/mol MEA. These shifts describe the size of the difference along the local isotherm. They leave its experimental cause undetermined.

- **313–333 K, α 0.35–0.50 (absorber window).** Aronu, Idris, Dugas and Wagner have median pairwise pressure ratios within about 25% of Aronu. Aronu is 1.61–1.73× Jou, and Hilliard is 0.60–0.73× Aronu. Hilliard benchmarked the apparatus against Jou.
- **313 K, α 0.50–0.60.** The two Aronu measurements near 0.52 track Wagner at higher pressure, while Jou and Hilliard agree at lower pressure. Tong starts at 0.530 and agrees with the lower group over the overlapping states.
- **393 K, α 0.15–0.50 (stripper).** Ma'mun and Tong have directional median pressure ratios of 0.93 and 1.05. The Tong row at 0.292 is about 2.4 combined uncertainty units above interpolated Ma'mun. Ma'mun and Tong median ratios to Jou are 1.79 and 1.55, respectively. Wagner is between the higher and lower series by the median ratios, and Xu is scattered.

All 11 Aronu absorber-window rows at 313 K lie above interpolated Jou. Nine are within two combined uncertainty units under the borrowed Aronu uncertainty and the selected Jou method uncertainty, which Jou assessed below α = 0.3. The observed pressure gap and its equivalent loading shift alone leave the responsible instrument or sampling error undetermined.

## Sources

The pressure and loading methods below come from each paper's own text, read from the Zotero PDFs. The retained rows are in [`pressure.csv`](../../../analyses/amines/results/prototype/mea-rich-stripper/pressure.csv) and [`inventory.csv`](../../../analyses/amines/results/prototype/mea-rich-stripper/inventory.csv). Where the table says "Table", the rows were read from the paper because the retained CSV lacks them.

| Source | Apparatus | How p_CO₂ is obtained | How loading is obtained | Stated uncertainty | Retained T, α near 30 wt% | Locator |
| --- | --- | --- | --- | --- | --- | --- |
| Jou et al. 1995 | Jerguson cell with magnetic pump that recirculates gas through the liquid; N₂ added to keep total pressure above atmospheric | GC analysis of N₂/CO₂ ratio, applied to total pressure minus Raoult's-law solvent pressure P_f | Liquid sample by BaCO₃ precipitation–titration and/or GC; rich (α > 0.5) GC samples quenched in 30% DGA | Loading ±3% (BaCO₃), ±2% (GC); T ±0.1 °C; P 0.1% of full scale; no p_CO₂ uncertainty stated | 273–423 K, 0.003–1.3; retained 313, 333 (fitted), 373, 393 (stripper) | pp. 140–142 (apparatus, "Results"); Table 2 p. 143 |
| Hilliard 2008 (40, 60 °C) | UT low-temperature apparatus: 1 L stirred glass reactor, gas circulated at atmospheric pressure with N₂ | Hot-gas FTIR (Gasmet DX-4000) | Sample cooled in vial, then titrated in parallel for CO₂ (acid evolution) and alkalinity | Vapor composition ±2% (expanded); loading ±2% relative standard | 313–333 K, 0.11–0.59 | Ch. II §2.3.4 pp. 27–29; benchmarking §2.3.6 p. 33 and §2.4.3 p. 37 |
| Aronu et al. 2011 | NTNU low-temperature circulating cells (Ma'mun 2006 design), 40–80 °C, atmospheric | NDIR on cooled gas bleed; Eq. 2 converts the dry-gas fraction to a partial pressure | Closed sampling into a cylinder of fresh solution, then BaCl₂ method and alkalinity titration | None stated for p or α in the sections read. The same group's apparatus gives ±2% and ±2% (Ma'mun 2005); this is an inference | p_CO₂ at 313–353 K; retained comparisons at 313 and 333 K, including 313 K rows at α 0.516 and 0.524 | §2.1 pp. 6394–6395; Table 4 |
| Idris et al. 2014 | One-bottle equilibrium cell, gas sampled ≥6 times | GC | BaCl₂ method | Per point in Table 2: α ±0.010–0.033, p ±9–49% | 313 K, 0.24–0.47 | §§2.2, 2.4 pp. 1426–1427; Table 2 |
| Wagner et al. 2013 | Headspace GC: 8 thermostatted 30 cm³ cells, ≥12 h, N₂ pressurisation and expansion to a sample loop | GC peak area calibrated against pure CO₂ | **Gravimetric (synthetic)** from charged masses, corrected for vapor CO₂ (< 0.6%) | p ±2% or ±0.4 kPa, whichever is larger; Table 6 gives CO₂ molality uncertainty of ±0.001–0.005 mol/kg water at 313 K. Divide by the row's MEA molality to get the numerator contribution to u(α) | 313, 353, 392 K, α to 0.59 (313 K) | Experimental section p. 885; Table 6 |
| Dugas and Rochelle 2011 (+ 2013 correction) | Wetted-wall column; absorption and desorption runs | p* is the zero-flux intercept of flux against log-mean driving force | Total inorganic carbon (TIC) analysis (acid sparge, IR) | Loading and p* ±5%; T ±1 K | 313–373 K, 0.23–0.50 | pp. 2188–2189; the correction states that the 40/60 °C data were first published in 2009 |
| Ma'mun et al. 2005 | NTNU high-temperature circulating cells (3 × 300 cm³), N₂ diluent | IR analyzer fraction × (P − water and MEA partial pressures from Wilson model) (Eq. 3) | BaCl₂ method; MEA re-titrated because of solvent losses | p ±2% expanded; loading ±2% relative standard; T ±0.5 °C | 393 K, α 0.16–0.42 | Experimental and Results pp. 631–633 |
| Tong et al. 2012 | Static cell with no inert gas, 10–12 h | **Total pressure minus solvent vapor pressure** measured before CO₂ addition | 0.5 µL pressure-lock syringe sample analysed by GC | u(α) ≈ ±0.006 (combined, model-based); u(P) = 0.06 kPa below 200 kPa; repeatability < 1.5% | 313 K (Table 3) and 393 K, 0.21–0.75 | §§2.1–2.4; Eq. 3; Table 3 p. 42 |
| Xu and Rochelle 2011 | Heated autoclave or calorimeter, total pressure | **P − P_N₂ − Raoult's-law water and MEA pressures** (Eq. 1) | TIC and acid titration at room temperature, corrected for CO₂ in vapor | None stated for p or α | 373–433 K, α 0.31–0.52 | §§2.2–3, p. 119 |

Kim et al. 2014 remain excluded. Their pressures come from a calorimeter that assumes constant solvent pressure, and they include two negative subtraction values at absorber conditions.

Pressure measurement falls into three classes:

- gas-composition ratio: Jou, Hilliard, Aronu, Idris, Ma'mun and Wagner;
- zero-flux: Dugas;
- total-pressure subtraction: Tong and Xu.

Loading measurement falls into three classes:

- liquid analysis after sampling: Jou, Hilliard, Aronu, Idris, Ma'mun, Tong and Xu;
- gravimetric preparation: Wagner;
- TIC on the circulating solvent: Dugas.

## What later papers say

- **Dugas and Rochelle 2011, p. 2190.** Up to α ≈ 0.45 the wetted-wall and literature data "fall on the same curve". At greater loading the wetted-wall p* "are greater than those from Hilliard or Jou". The authors attribute the disagreement to "difficulties in sampling and analyzing the rich solutions with high CO₂ partial pressure".
- **Aronu et al. 2011, §4.2 p. 6400.** The data of Goldman–Leibush and of Shen–Li are "somewhat high", and those of Lee et al. (1976) and Jou et al. (1995) are "somewhat low". The Aronu data lie between them as "a trade-off between different sets of data". The authors report that Hessen (2010) asked whether the Jou data "at absorber conditions indicated too low partial pressures", because a model based on them gave pressures that were too low against pilot-plant data in CO2SIM.
- **Hessen et al. 2010, §4.** For 30 wt% MEA, "the dataset of Jou et al. is given more weight even though the majority of the other datasets indicate slightly higher partial pressures". The pilot-plant comparison is reported only through Aronu; I did not read it.
- **Wagner et al. 2013, comparison with literature.** The 7 m literature shows "a large scattering". The 313 K data agree best with Kadiwala (about 8%). At 393 K and α < 0.49 they agree with Aronu and Goldman–Leibush within 7%, but data at 0.5 < α < 0.7 deviate by up to 40%. Jou is not singled out.
- **Ma'mun et al. 2005, pp. 631 and 633.** At 393 K their data agree with Jou above α = 0.36. They report that Lee et al. (1976) show a consistent loading deviation of −0.04 from Jou.
- **Tong et al. 2012, §2.4.** At 313 K their data "agree well with Jou". Lee and Shen–Li differ from Jou by about 0.04 in loading, which Jou attributed to residual CO₂ in Lee's acid analysis. This is a precedent, in this same system, for a loading-analysis offset of the size found here.
- **Xu and Rochelle 2011, §3.** At 100–150 °C the data compare "favorably" with Jou.
- **Compilations.** Morgan et al. (2017), Table 6, use seven CO₂ partial-pressure sources in their regression (Aronu, Hilliard, Jou, Dugas, Lee, Xu and Ma'mun). The discussion of Fig. 2 explicitly excludes α > 0.6 to focus on the post-combustion capture operating region. Zhang et al. (2011) choose Jou, Ma'mun, Hilliard and Xu. Neither is a critical evaluation. Neither the library nor one standard web search found a dedicated critical evaluation of MEA VLE data, so nothing was added to Zotero.

## Consistency check

**Method.** The comparison uses the [raw observation CSVs](../../../data/reference/MEA/observations/vapor_liquid_equilibrium) for nominal 30 wt% MEA, including the 7 mol MEA/kg water series. It uses CO₂ partial pressures only, with Wagner loading calculated from the reported CO₂ and MEA molalities. Each nominal isotherm admits rows within ±2 K of 313.15, 333.15, 373.15 or 393.15 K, using the recorded series assignment where present. Jou uses the loading column in the original Jou CSV.

For A → B, the loading cut selects rows of A. The full isotherm of B supplies the bracketing points, including points outside the cut. Interpolate ln p of B linearly in α at each bracketed row of A. The local slope uses the nearest lower and upper points in loading order, with the higher-pressure entry at a duplicate lower endpoint and the lower-pressure entry at a duplicate upper endpoint. Only bracketed rows count. The reported medians are taken on the pressure ratios themselves and on the equivalent Δα values, ln(p_A/p_B) divided by B's local d ln p/dα. An even count uses the arithmetic mean of the two central values. At 333 K, for example, Hilliard/Aronu gives ratios of 0.779 and 0.421, yielding an arithmetic median of 0.60. Taking the median in log space gives 0.57 after exponentiation.

The 2u counts are conditional screening comparisons. Published uncertainty scales serve as inputs even where coverage conventions differ. Combine the pressure and loading terms and the two sources in quadrature after dividing pressure uncertainty by pressure and multiplying loading uncertainty by B's local log-pressure slope. For B, linearly interpolate the relative pressure and absolute loading uncertainty scales between the bracketing points. Use Ma'mun's 2% scales for Aronu as an assumption from another apparatus. For Jou, use the reported 3% BaCO₃ loading error, assessed below α = 0.3, with no pressure term. For Xu use only the partner's scales because Xu provides neither. Tong's total-pressure uncertainty serves as the pressure scale. For Wagner use the Table 6 pressure uncertainty rule and combine the CO₂ and MEA molality contributions to loading.

### 313–333 K, α 0.35–0.50 (absorber)

| A → B | T (K) | n | Median p_A/p_B | Median Δα | Within 2u |
| --- | ---: | ---: | ---: | ---: | ---: |
| Idris → Aronu | 313 | 6 | 0.93 | −0.002 | 6/6 |
| Wagner → Aronu | 313 | 2 | 1.05 | +0.001 | 2/2 |
| Aronu → Dugas | 313 | 11 | 0.83 | −0.006 | 11/11 |
| Hilliard → Aronu | 313 | 10 | 0.73 | −0.014 | 9/10 |
| Aronu → Jou | 313 | 11 | 1.61 | +0.025 | 9/11 |
| Hilliard → Jou | 313 | 10 | 1.14 | +0.006 | 9/10 |
| Aronu → Dugas | 333 | 4 | 0.80 | −0.011 | 4/4 |
| Hilliard → Aronu | 333 | 2 | 0.60 | −0.024 | 1/2 |
| Aronu → Jou | 333 | 4 | 1.73 | +0.022 | 3/4 |
| Hilliard → Jou | 333 | 2 | 1.11 | +0.010 | 1/2 |

**The Jou row at 604 Pa depends on how its loading is chosen.** Jou Table 2 gives α = 0.461 by GC and 0.486 by BaCO₃. The retained α is their mean, 0.4735. The Jou/Aronu ratios are 0.63 at the GC loading, 0.37 at the mean and 0.25 at the BaCO₃ loading. The GC ratio is 1.7 times the ratio at the mean. With the GC loading for this row, all 11 Aronu rows still lie above Jou, by factors of 1.2–2.2 compared with 1.3–2.8 using the mean.

The five dual-loading rows in the reported objective and the five manuscript held-out rows use the arithmetic mean. Three of the manuscript held-out rows also enter the #450 stripper window and retain their means in the initial prototype. The two #450-only dual-loading states at 9.770 and 5.809 MPa use GC loadings of 0.780 and 0.719. The later loading-error prototype evaluates GC-first as a separate loading rule. [Jou loading audit](../../../analyses/amines/results/prototype/mea-loading-error/jou-dual-loadings.csv)

### 313 K, α 0.50–0.60 (rich absorber)

| A → B | n | Median p_A/p_B | Median Δα | Within 2u |
| --- | ---: | ---: | ---: | ---: |
| Tong → Jou | 2 | 1.02 | +0.001 | 2/2 |
| Hilliard → Jou | 3 | 1.13 | +0.003 | 3/3 |
| Tong → Hilliard | 2 | 0.86 | −0.005 | 2/2 |
| Wagner → Jou | 6 | 3.13 | +0.041 | 1/6 |
| Wagner → Hilliard | 5 | 2.68 | +0.034 | 0/5 |
| Wagner → Tong | 4 | 3.27 | +0.041 | 0/4 |
| Aronu → Wagner | 2 | 1.16 | +0.004 | 2/2 |
| Aronu → Jou | 2 | 3.27 | +0.045 | 0/2 |
| Aronu → Hilliard | 2 | 3.12 | +0.039 | 0/2 |

Two of the four bracketed Tong → Jou rows fall inside the band. Extending the lower cut to 0.49 gives seven Wagner → Jou rows with a median ratio of 2.88.

| Aronu α (mol/mol) | Aronu p (kPa) | p_Aronu/p_Wagner | p_Aronu/p_Jou | p_Aronu/p_Hilliard |
| ---: | ---: | ---: | ---: | ---: |
| 0.516 | 8.5583 | 1.12 | 3.08 | 2.99 |
| 0.524 | 11.812 | 1.19 | 3.45 | 3.24 |

Dugas ends at α = 0.496 and Tong begins at 0.530. The two Wagner pressures used in the #450 absorber fits were at α = 0.4672 and 0.4929.

### 373–393 K (stripper)

Use α 0.15–0.50 for 393 K. The 373 K comparison uses all bracketed Xu rows.

| A → B | T (K) | n | Median p_A/p_B | Median Δα | Within 2u |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ma'mun → Tong | 393 | 15 | 0.93 | −0.006 | 15/15 |
| Tong → Ma'mun | 393 | 8 | 1.05 | +0.004 | 7/8 |
| Ma'mun → Jou | 393 | 19 | 1.79 | +0.044 | 1/19 |
| Tong → Jou | 393 | 12 | 1.55 | +0.028 | 5/12 |
| Wagner → Ma'mun | 393 | 9 | 0.74 | −0.029 | 0/9 |
| Wagner → Tong | 393 | 8 | 0.67 | −0.036 | 0/8 |
| Wagner → Jou | 393 | 9 | 1.38 | +0.024 | 4/9 |
| Xu → Jou | 393 | 9 | 1.27 | +0.013 | 6/9 |
| Xu → Tong | 393 | 7 | 0.85 | −0.012 | 3/7 |
| Xu → Ma'mun | 393 | 5 | 0.82 | −0.015 | 3/5 |
| Xu → Jou | 373 | 8 | 1.56 | +0.032 | 2/8 |

With the narrower α 0.30–0.50 cut at 393 K, Ma'mun → Tong has 10 comparisons and a median ratio of 0.95, and Tong → Ma'mun has six with a median of 1.02. All 16 fall within 2u under the adopted propagation. The wider cut includes the Tong row at α = 0.292, which reports 44.45 kPa versus 39.53 kPa interpolated from Ma'mun, about 2.4 combined uncertainty units apart.

Xu is internally scattered. At 393 K, α = 0.385 and 0.387 give 108 and 62 kPa.

### Offsets by method

- **Total-pressure subtraction is not systematically biased.** Tong agrees with Ma'mun's gas-analysis data at 393 K and with Jou at 313 K. Xu scatters on both sides.
- **Gravimetric loading** (Wagner) agrees with Aronu below 0.50 and near 0.52. On an increasing isotherm, unaccounted loss of charged CO₂ would lower the actual liquid loading below the assigned loading and yield pressure below the curve at the assigned loading. The pressure differences leave the cause undetermined.
- **Liquid-analysis loading** varies by laboratory. Aronu, Idris and Ma'mun use the BaCl₂ method with closed sampling. They agree with Dugas's TIC values and with Tong at 393 K. Jou's analysis gives higher loading at a given pressure at 313–393 K for α ≤ 0.5, by 0.02–0.04. Its own GC and BaCO₃ values differ by 0.025 at 313 K and 604 Pa.

## Recommendation for a process-oriented MEA fit

These are engineering judgments from the comparison above.

1. **Absorber, 313–333 K, α 0.35–0.50.** Use Aronu, Idris, Dugas and Wagner (α ≤ 0.50) as the primary pressure targets. Weight Jou and Hilliard down in this window, or express their residual as a loading uncertainty of about 0.02–0.03 mol/mol. A fixed 0.30 log-pressure scale can be smaller than the equivalent log-pressure uncertainty at the rich end. Keep Jou and Hilliard in the comparison, with the 2u count interpreted under the stated assumptions.

   *Evidence strength: moderate.* Four methods with independent loading analysis agree, and two papers report the same direction of discrepancy for Jou at absorber conditions: Dugas p. 2190 and Hessen via Aronu §4.2. Against this, Hilliard is not independent of Jou because it was benchmarked to Jou, and no paper identifies the cause.
2. **Rich absorber bottom, 313 K, α > 0.50.** Retain both pressure groups in the comparison. Aronu corroborates Wagner near 0.52, and Tong corroborates Jou and Hilliard over their overlap starting at 0.530. The comparison supports no blanket discount for Wagner above 0.50.
3. **Stripper, 373–393 K.** Give Ma'mun and Tong priority where their data overlap. At 393 K their median pressures relative to interpolated Jou are 1.79 and 1.55. Give less weight to Xu because of the internal scatter and the unquantified uncertainty of the solvent subtraction. Wagner at 393 K lies between the higher and lower groups by the median ratios.

4. **Record a single loading-choice rule for Jou rows that report both GC and BaCO₃ values.** The reported objective and the overlapping manuscript comparisons use the mean, while the two #450-only dual-loading additions use GC. Jou's check below α = 0.3 gives smaller error for GC (±2% versus ±3%). Applying that preference at higher loadings is an engineering choice.

Adding both windows in PAS worsened the original Hilliard and Jou groups. At the retained endpoints, PS averaged 57.0% low on the nine additional high-pressure Jou rows and PAS averaged 55.9% low. The comparison leaves the contributions of the data and model to the remaining absorber gap unresolved.

## Reading record

All sources were read from the Zotero PDFs with pdftotext. `literature/` has no reading copy for any of them, and `missing-markdown.csv` lists Hilliard and Jou. Equations were not transcribed; Ma'mun Eq. 3 and Xu Eq. 1 are described in words because the extracted text was garbled.

- **Read in full or by section:**
  - Jou 1995: apparatus, procedure, results and Table 2.
  - Hilliard 2008: Ch. II §§2.3.3–2.3.6 and §2.4.3.
  - Aronu 2011: §2.1 and §4.2.
  - Wagner 2013: Experimental, comparison with literature, and Table 6.
  - Idris 2014: §§2.2–2.4 and Table 2.
  - Ma'mun 2005: introduction, Experimental and Results.
  - Tong 2012: §§2.1–2.4 and Table 3.
  - Xu and Rochelle 2011: §§2–3.
  - Dugas and Rochelle 2011: Experimental, Data Interpretation and Results p. 2190; the 2013 correction.
  - Hessen et al. 2010: §4 passages on Jou weighting.
  - Morgan et al. 2017: Table 6 and the regression loading cutoff in the discussion of Fig. 2.
  - Zhang et al. 2011: data-selection passage.
- **Not read:**
  - Hilliard Appendices C and D (loading procedure detail and the tabulated values; the retained rows were used).
  - Aronu Table 4 (the retained transcription was used).
  - Hessen's CO2SIM pilot-plant comparison, known only through Aronu's sentence.
  - Lee et al. 1976.
- **Inference, not from a paper:**
  - Aronu's uncertainty, by analogy with Ma'mun's apparatus.
  - The 2u consistency criterion and the weighting advice.
