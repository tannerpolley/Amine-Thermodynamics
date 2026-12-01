# CO₂ partial pressure over 30 wt% MEA: which data sets agree

Research note for [#450](https://github.com/tannerpolley/Amine-Thermodynamics/issues/450), 1 December 2026. Basis: nominal 30 wt% (7 m) unloaded MEA, loading α in mol CO₂/mol MEA, CO₂ partial pressure p in Pa.

## Result

No single data set or measurement method is uniformly high or low. The disagreements are about the size of a systematic **loading** error of 0.01–0.04 mol/mol. They are not plausible pressure-measurement errors. Near α = 0.5 the slope d ln p/dα is 16–50, so a loading bias of 0.02–0.03 produces the observed factor of 1.5–3 in pressure.

- **313–333 K, α 0.35–0.50 (absorber window).** Four independent methods agree within about ±25%: Aronu (circulating cell, NDIR), Idris (cell, GC), Dugas (wetted-wall zero flux) and Wagner (headspace GC with gravimetric loading). Jou and Hilliard lie 1.4–2× lower, equivalent to a loading offset of +0.01 to +0.03 against the others. Hilliard benchmarked their apparatus against Jou, so the two sets are not fully independent.
- **313 K, α 0.50–0.60.** The pattern reverses. Jou, Hilliard and Tong (static, total-pressure subtraction) agree with each other within 0.86–1.25×. Wagner lies 2.7–3.3× above all three, equivalent to a loading offset of 0.03–0.04.
- **393 K, α 0.15–0.50 (stripper).** Ma'mun and Tong agree within stated uncertainty on all 16 overlapping comparisons. Jou is 1.5–1.75× lower, Wagner lies between the two, and Xu scatters around Jou.

Jou is on the low side in three of these four comparisons. The exception is the rich 313 K region, where an independent static method (Tong) agrees with Jou. The absorber-window gap is real and systematic: 11 of 11 Aronu rows are above Jou. It still lies mostly within two combined *stated* loading uncertainties (9 of 11 rows), because the stated ±2–3% loading uncertainty becomes a factor of about 2.7 in pressure at the rich end. The evidence identifies which sets agree. It does not identify which loading analysis is correct.

## Sources

The pressure and loading methods below come from each paper's own text, read from the Zotero PDFs. The retained rows are in [`pressure.csv`](../../../analyses/amines/results/prototype/mea-rich-stripper/pressure.csv) and [`inventory.csv`](../../../analyses/amines/results/prototype/mea-rich-stripper/inventory.csv). Where the table says "Table", the rows were read from the paper because the retained CSV lacks them.

| Source | Apparatus | How p_CO₂ is obtained | How loading is obtained | Stated uncertainty | Retained T, α near 30 wt% | Locator |
| --- | --- | --- | --- | --- | --- | --- |
| Jou et al. 1995 | Jerguson cell with magnetic pump that recirculates gas through the liquid; N₂ added to keep total pressure above atmospheric | GC analysis of N₂/CO₂ ratio, applied to total pressure minus Raoult's-law solvent pressure P_f | Liquid sample by BaCO₃ precipitation–titration and/or GC; rich (α > 0.5) GC samples quenched in 30% DGA | Loading ±3% (BaCO₃), ±2% (GC); T ±0.1 °C; P 0.1% of full scale; no p_CO₂ uncertainty stated | 273–423 K, 0.003–1.3; retained 313, 333 (fitted), 373, 393 (stripper) | pp. 140–142 (apparatus, "Results"); Table 2 p. 143 |
| Hilliard 2008 (40, 60 °C) | UT low-temperature apparatus: 1 L stirred glass reactor, gas circulated at atmospheric pressure with N₂ | Hot-gas FTIR (Gasmet DX-4000) | Sample cooled in vial, then titrated in parallel for CO₂ (acid evolution) and alkalinity | Vapor composition ±2% (expanded); loading ±2% relative standard | 313–333 K, 0.11–0.59 | Ch. II §2.3.4 pp. 27–29; benchmarking §2.3.6 p. 33 and §2.4.3 p. 37 |
| Aronu et al. 2011 | NTNU low-temperature circulating cells (Ma'mun 2006 design), 40–80 °C, atmospheric | NDIR on cooled gas bleed; Eq. 2 converts the dry-gas fraction to a partial pressure | Closed sampling into a cylinder of fresh solution, then BaCl₂ method and alkalinity titration | None stated for p or α in the sections read. The same group's apparatus gives ±2% and ±2% (Ma'mun 2005); this is an inference | p_CO₂ at 313–353 K; retained 313, 333 K, α 0.35–0.49 | §2.1 pp. 6394–6395; Table 4 |
| Idris et al. 2014 | One-bottle equilibrium cell, gas sampled ≥6 times | GC | BaCl₂ method | Per point in Table 2: α ±0.010–0.033, p ±9–49% | 313 K, 0.24–0.47 | §§2.2, 2.4 pp. 1426–1427; Table 2 |
| Wagner et al. 2013 | Headspace GC: 8 thermostatted 30 cm³ cells, ≥12 h, N₂ pressurisation and expansion to a sample loop | GC peak area calibrated against pure CO₂ | **Gravimetric (synthetic)** from charged masses, corrected for vapor CO₂ (< 0.6%) | p ±2% or ±0.4 kPa, whichever is larger; α about ±0.001 mol/kg | 313, 353, 392 K, α to 0.59 (313 K) | Experimental section p. 885; Table 6 |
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
- **Compilations.** Morgan et al. (2017), Table 6, regress Aronu, Hilliard, Jou, Dugas, Lee, Xu and Ma'mun together without screening the data. Zhang et al. (2011) choose Jou, Ma'mun, Hilliard and Xu. Neither is a critical evaluation. Neither the library nor one standard web search found a dedicated critical evaluation of MEA VLE data, so nothing was added to Zotero.

## Consistency check

**Method.** The retained rows come from the P0 arm of `pressure.csv`, plus five richer Wagner 313 K rows from Table 6 and four Tong 313 K rows from Table 3. Rows are grouped by nominal isotherm, within ±2 K. For each pair of sources A and B, ln p of B is interpolated linearly in α between B's bracketing rows at each row of A. The tables report:

- the median p_A/p_B;
- the median equivalent loading shift, ln(p_A/p_B) divided by B's local d ln p/dα;
- how many rows fall within two combined stated uncertainties, with loading uncertainty converted to ln p through that slope.

Jou has no stated pressure uncertainty, so only its loading term is used. Xu has neither, so its comparisons test only the partner's uncertainty. The calculation is a scratch script and was not retained. Every number below can be reproduced from the rows and rules given here.

### 313–333 K, α 0.35–0.50, against Aronu

| Source | T (K) | n | p / p_Aronu | Equivalent Δα | Within 2u |
| --- | ---: | ---: | ---: | ---: | ---: |
| Idris | 313 | 5 | 0.98 | −0.001 | 5/5 |
| Wagner | 313 | 4 | 1.03 (Aronu vs Wagner 0.97) | +0.001 | 4/4 |
| Dugas | 313 | 11 | 1.20 (Aronu vs Dugas 0.83) | +0.006 | 11/11 |
| Hilliard | 313 | 8 | 0.73 | −0.014 | 7/8 |
| Jou | 313 | 11 | 0.62 (Aronu vs Jou 1.61) | −0.025 | 9/11 |
| Dugas | 333 | 4 | 1.25 (Aronu vs Dugas 0.80) | +0.011 | 4/4 |
| Hilliard | 333 | 2 | 0.57 | −0.024 | 1/2 |
| Jou | 333 | 4 | 0.58 (Aronu vs Jou 1.73) | −0.022 | 3/4 |

Where A has few rows in B's range, the table uses the reverse direction, which has more rows. Hilliard against Jou is 1.16 at 313 K (14 of 15 within 2u) and 1.21 at 333 K.

**The Jou row at 604 Pa depends on how its loading is chosen.** Jou Table 2 gives α = 0.461 by GC and 0.486 by BaCO₃. The retained row uses their mean, 0.4735. Against Aronu, the GC value gives p/p_Aronu = 0.63, the mean 0.37 and BaCO₃ 0.25. Rows in the retained fit set average the GC and BaCO₃ values where both exist. The hot additional states use GC where it is available. That choice alone moves this point by a factor of 1.7. With the GC loading for this row, all 11 Aronu rows still lie above Jou, by factors of 1.2–2.2 instead of 1.3–2.8.

### 313 K, α 0.50–0.60

| Pair | n | Median p_A/p_B | Equivalent Δα | Within 2u |
| --- | ---: | ---: | ---: | ---: |
| Tong vs Jou | 4 | 1.02 | +0.001 | 4/4 |
| Hilliard vs Jou | (from above) | 1.16 | +0.007 | — |
| Tong vs Hilliard | 2 | 0.86 | −0.005 | 2/2 |
| Wagner vs Jou | 7 | 2.88 | +0.042 | 0/7 |
| Wagner vs Hilliard | 6 | 2.68 | +0.032 | 1/6 |
| Wagner vs Tong | 4 | 3.27 | +0.041 | 0/4 |

Aronu has no 313 K rows above 0.489, and Dugas none above 0.496. Neither set can test this band.

### 373–393 K (stripper)

| Pair | T (K) | n | Median p_A/p_B | Equivalent Δα | Within 2u |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ma'mun vs Tong | 393 | 10 | 0.95 | −0.005 | 10/10 |
| Tong vs Ma'mun | 393 | 6 | 1.02 | +0.002 | 6/6 |
| Ma'mun vs Jou | 393 | 10 | 1.75 | +0.042 | 1/10 |
| Tong vs Jou | 393 | 10 | 1.48 | +0.024 | 5/10 |
| Wagner vs Ma'mun / Tong / Jou | 393 | 4–8 | 0.74 / 0.70 / 1.26 | −0.025 / −0.034 / +0.016 | 0, 0, 3 |
| Xu vs Jou / Tong / Ma'mun | 393 | 7 / 5 / 3 | 0.98 / 0.85 / 0.59 | −0.002 / −0.011 / −0.039 | 4, 1, 1 |
| Xu vs Jou | 373 | 8 | 1.56 | +0.032 | 2/8 |

Xu is internally scattered. At 393 K, α = 0.385 and 0.387 give 108 and 62 kPa.

### Offsets by method

- **Total-pressure subtraction is not systematically biased.** Tong agrees with Ma'mun's gas-analysis data at 393 K and with Jou at 313 K. Xu scatters on both sides.
- **Gravimetric loading** (Wagner) agrees with the high group below α = 0.50 and is the outlier above it. A loss or incomplete uptake of charged CO₂ would make the reported loading too high and the pressure appear high, which is consistent with this pattern. I did not find evidence for that mechanism in the paper; it is an inference.
- **Liquid-analysis loading** varies by laboratory. Aronu, Idris and Ma'mun use the BaCl₂ method with closed sampling. They agree with Dugas's TIC values and with Tong at 393 K. Jou's analysis gives higher loading at a given pressure at 313–393 K for α ≤ 0.5, by 0.02–0.04. Its own GC and BaCO₃ values differ by 0.025 at 313 K and 604 Pa.

## Recommendation for a process-oriented MEA fit

Both points below are engineering judgment from the comparison above. Neither is an established convention.

1. **Absorber, 313–333 K, α 0.35–0.50.** Use Aronu, Idris, Dugas and Wagner (α ≤ 0.50) as the primary pressure targets. Weight Jou and Hilliard down in this window, or express their residual as a loading uncertainty of about 0.02–0.03 mol/mol. A fixed 0.30 log-pressure scale does not represent that uncertainty: at the rich end it under-weights the actual uncertainty by a factor of 2–3. Keep Jou and Hilliard in the fit, because they agree with every other set below α ≈ 0.40 and the gap is within stated loading uncertainty.

   *Evidence strength: moderate.* Four methods with independent loading analysis agree, and two papers report the same direction of discrepancy for Jou at absorber conditions: Dugas p. 2190 and Hessen via Aronu §4.2. Against this, Hilliard is not independent of Jou because it was benchmarked to Jou, and no paper identifies the cause.
2. **Rich absorber bottom, 313 K, α > 0.50.** Do not let Wagner's rows above 0.50 anchor the fit. Jou, Hilliard and Tong agree there, and Tong uses an independent pressure method.

   *Evidence strength: moderate to weak.* There are three sets against one, and the window contains few rows.
3. **Stripper, 373–393 K.** Use Ma'mun and Tong as the primary targets; they are mutually consistent within stated uncertainty. Weight Jou down by about the same loading-sized amount as in point 1, since it lies 1.5–1.75× below them at 393 K. Weight Xu down because of its internal scatter, its missing stated uncertainty and its Raoult's-law solvent subtraction. Wagner at 393 K lies between the groups and can stay at normal weight.

   *Evidence strength: moderate* for Ma'mun–Tong agreement and Jou's offset; weak for any Xu conclusion.
4. **Record a single loading-choice rule for Jou rows that report both GC and BaCO₃ values.** At least one fitted 313 K row averages them while the hot additions use GC. Jou states that GC has the smaller error, ±2% against ±3%. That supports GC first, but this is my reading, not Jou's instruction.

The prototype's PAS result is consistent with these points. Hilliard and Jou were the groups that worsened when the independent rows were added, and PAS still averaged 57% low on the nine high-pressure Jou rows. The evidence above does not decide whether the remaining absorber gap reflects the model form or the data.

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
  - Morgan et al. 2017: Table 6.
  - Zhang et al. 2011: data-selection passage.
- **Not read:**
  - Hilliard Appendices C and D (loading procedure detail and the tabulated values; the retained rows were used).
  - Aronu Table 4 (the retained transcription was used).
  - Hessen's CO2SIM pilot-plant comparison, known only through Aronu's sentence.
  - Lee et al. 1976.
- **Inference, not from a paper:**
  - Aronu's uncertainty, by analogy with Ma'mun's apparatus.
  - The mechanism for Wagner's high values above α = 0.50.
  - The 2u consistency criterion and the weighting advice.
