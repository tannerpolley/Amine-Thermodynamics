# Paper 2 piperazine Stage 1

The primary 11-coordinate refit has nine resolved liquid descents after three penalty rounds. Two additional NMR states at fixed 100 kPa have vapor-side descents. One state is indeterminate. The third-round endpoint is retained for comparison. The strict zero-descent requirement was missed.

## Calibration and held-out campaigns

Pressure entries are AARD in percent. NMR entries are mole-fraction RMSE. Yi (2024) Table 3 reports regression AARD on the six indicated row sets. Stage 1 uses only Hilliard D.5 CO₂ pressure and Ermatchkov 2003 NMR for reactive fitting. The loaded D.5 PZ partial pressure is a different observable at calibration conditions.

| Campaign and observable | Role | Rows | Primary unpenalized | Primary round 3 | Bicarbonate control | Piperidine | Yi |
|---|---|---:|---:|---:|---:|---:|---:|
| Hilliard D.5 · CO₂ | Correlation | 62 | 19.7 | 20.7 | 19.8 | 19.4 | 18.0 |
| Ermatchkov 2003 · monocarbamate fraction | Correlation | 121 | 0.0366 | 0.0369 | 0.0365 | 0.0367 | — |
| Ermatchkov 2003 · dicarbamate fraction | Correlation | 111 | 0.0291 | 0.0289 | 0.0291 | 0.0291 | — |
| Ermatchkov 2006 · CO₂ | Extrapolation + Prediction | 52 | 15.0 | 15.5 | 14.9 | 15.5 | 7.8 |
| Hartono 2021 · CO₂ | Prediction | 28 | 12.4 | 12.9 | 12.2 | 12.0 | 7.8 |
| Hartono 2021 · total | Prediction | 14 | 21.1 | 13.2 | 20.3 | 21.5 | 20.4 |
| Hilliard D.2 · PZ | Prediction | 46 | 78.4 | 78.4 | 78.4 | 78.3 | — |
| Hilliard D.2 · water | Prediction | 46 | 8.6 | 8.6 | 8.6 | 8.6 | — |
| Hilliard D.5 · PZ | Prediction | 62 | 95.1 | 95.3 | 94.9 | 94.7 | — |
| Derks 2005 · CO₂ | Extrapolation | 58 | 33.8 | 30.2 | 33.1 | 33.4 | 27.9 |
| Xu & Rochelle 2011 · total | Extrapolation | 159 | 26.0 | 24.4 | 27.1 | 27.9 | — |
| Xu & Rochelle 2011 · CO₂ from Eq. 1 | Extrapolation | 159 | 42.9 | 44.6 | 44.0 | 46.4 | 22.3 |
| Kamps 2003 · total | Extrapolation | 94 | 38.2 | 50.3 | 38.7 | 93/94 available | — |
| Bishnoi 2000 · CO₂ | Extrapolation | 17 | 18.6 | 19.0 | 18.6 | 18.4 | — |
| Dugas 2011 · CO₂ | Extrapolation | 16 | 23.4 | 24.3 | 23.3 | 23.8 | — |

Ermatchkov 2006 includes 37 rows at 313/353 K and 15 extrapolation rows at 393 K. All 58 Derks rows are below 0.89 mol/kg water and 12 exceed loading 1 mol CO₂/mol PZ. Xu Table 1 reports measured total pressure and an Eq. 1 estimate of CO₂ partial pressure. Kamps includes 94 corrected-temperature rows after excluding the observed solid. The 16 Dugas rows at 80/100 °C exclude the published 40/60 °C overlap. Derks and Bishnoi molarity conversions use a 1.00 kg/L stock density. The row files preserve source locators, units, solver outcomes, residuals and all source exclusions. [Campaign and subset results](campaigns.csv) · [Input provenance](../inputs/stage1-sources.json)

## Stability and parameter uncertainty

| Arm and stage | Passed | Descending | With liquid descent | Indeterminate | Time, s | Peak fit RSS, MiB |
|---|---:|---:|---:|---:|---:|---:|
| Primary, unpenalized | 3,715 | 177 | 174 | 1 | 402 | — |
| Primary, round 1 | 3,801 | 41 | 39 | 51 | 428 | 445 |
| Primary, round 2 | 3,880 | 11 | 9 | 2 | 430 | 470 |
| Primary, round 3 | 3,881 | 11 | 9 | 1 | 519 | 434 |
| Bicarbonate control, unpenalized | 3,675 | 218 | 215 | 0 | 549 | — |
| Piperidine, unpenalized | 3,716 | 176 | 173 | 1 | 474 | — |

Each complete search covers 3,564 stock/temperature/loading/compression combinations and 329 additional distinct measured parents. Vapor trials include only H₂O, CO₂ and PZ. All 344 historical vapor seeds were projected and renormalized at their original packing. Of the 3,614 full-precision original tuples of kind, support, composition and packing, 3,613 remain distinct after projection. The first tier tests 305 representatives. The fallback tests every applicable distinct witness when its trigger fires. The stratified audit agreed on **32 of 32** overall minima and descent decisions, with five descents and 23 fallbacks in 16.5 s. Eight supplied-only minima differed, by at most 0.00150 TPD/RT. [Audit receipt](reported/audit.json.gz) · [Full search counts](stability.csv)

The bicarbonate control estimates k = −0.351 with conditional SE 1.54. Freeing this twelfth coordinate lowers the unpenalized calibration cost from 20,784.57 to 20,778.46 (0.029%). The primary final calibration cost is 20,104.29. The fitted PZ and HPZCOO permittivity coefficients in the piperidine arm are 0.10334 L/mol and 1193.96 K, obtained from the pure-PZ saturated-liquid EOS density and the piperidine analog. The MEA-transfer arms use 0.73099 L/mol and 1019.08 K.

The primary penalty fits used 20, 34 and 36 active rows at 1.05 and 3.0 times the current bubble pressure. Each fit ran in a subprocess under the 1 GiB aggregate RSS guard. Numerical refusals and their diagnostics are retained under `diagnosis/`. For the second round, an unrelated positive trial stalled while the liquid minimum was already resolved. Omitting trace carbonate (less than 10⁻²⁶ mole fraction) from two admitted cuts reproduced their signed minima and gave defined derivatives. In round three the corresponding trace-hydroxide face matched the original admission value within 2 × 10⁻¹⁰ TPD/RT. The complete grid retains all native liquid trial supports.

None of the 12 reduced-attraction anchors passed the primary active states. Additional reduced-attraction probes cleared 12 of the 13 challenged states together, with a remaining negative TPD/RT of −0.0186 at a fixed-pressure NMR state. No anchor qualified for the ten-halving retreat. The primary final unavailable state is Ermatchkov T2 row 16, where a trial stationary residual of 1.04 × 10⁻⁸ exceeds the 10⁻¹⁰ criterion. All 3,893 state keys are accounted for. [Primary endpoint](reported/final.json.gz) · [Anchor attempts](reported/retreat.json.gz)

## Loaded hexahydrate check

The PZ·6H₂O law was refitted to the 24 Fosbøl Table 1 hexahydrate rows using the Stage 1 aqueous endpoint. At 8 and 10 m, the primary final curves decrease at all 17 sampled loadings from 0 to 0.40 mol CO₂/mol alkalinity. The 20 °C crossings are 0.251 and 0.273, respectively. The 8 m prediction is 20.1 °C at 0.250. The 10 m prediction is 14.8 °C at 0.325, 10.4 °C at 0.350 and −2.4 °C at 0.400. A12 gave 21.2 °C at 0.325 and an upward turn. The unpenalized refit still turns upward above 0.350. The final refit removes that turn on the sampled interval, while Freeman Fig. 1 still places the 10 m curve near 0 °C around 0.33. [Final curves](reported/freeman.json.gz) · [Unpenalized curves](reported/freeman-unpenalized.json.gz)

## Reproduction and inputs

The six shared species, water/inorganic interactions and R1–R3 come from the reported Paper 1 MDEA A endpoint, SHA-256 `e955c252bc664459fbf03cf9e27050b1ef4f5b86be3bc7d792949e8fcbcf2bc0`. Reaction reference pressure is 100 kPa. Born and Debye–Hückel diameters equal σ for all four spherical ions. Packing diameters are 0.88σ. HPZCOO remains liquid-only. Two early diagnostics used the archived fixed-Born chart and are retained separately. Every tabulated arm uses the tied diameters.

The Hartono 2013 binary refit uses 23 inliers and replays the 24th row separately. Its PZ–water coefficients reproduce −0.197645 and 0.00112501 K⁻¹ about 353.15 K. Each frozen Hamborg protonation law replays 24 measurements. Hartono 2021 Tables 4 and 5 on page 5 supply 28 CO₂ and 14 total pressures at 12.9 mass % PZ. The transcription records each row and the source PDF SHA-256. [Upstream fits](upstream.json.gz) · [Hartono transcription](../inputs/hartono_2021_pz.csv)

From the repository root, use the locked `epcsaft==0.1.2` wheel from `38fba6d4`, SHA-256 `9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1`.

```sh
AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 uv run --locked python -m analyses.pz.run all
```

[Compact summary](summary.json) · [Campaigns, search accounting and endpoint diagnostics](summary.json.gz)
