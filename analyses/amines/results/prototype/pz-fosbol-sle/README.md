# Equilibrium solid–liquid benchmark for aqueous piperazine

At 1 bar, the Fosbøl-anchored model places the congruent PZ·6H₂O maximum at 314.84 K (41.69 °C) and 0.44346 PZ mass fraction, compared with Table 1's highest observed **hexahydrate** point of 45.6 °C at 0.4356 (the full Table 1 reaches 90.7 °C at 0.8977 in the anhydrous PZ region). The model reproduces both unloaded eutectic compositions closely, but places the hemihydrate–anhydrous peritectic at 0.777 PZ mass fraction, well above the observed change near 0.71. In the unloaded AMP + PZ blend, only 5 of 17 observed ice rows have ice as the first predicted solid. These phase errors matter even where the assigned-solid temperature agrees with experiment.

## Sources and roles

Fosbøl et al. (2011) measured the three unloaded systems at atmospheric pressure using freezing-point depression, dissolution with the modified apparatus, and titration (§2 and Tables 1–3). The 86 observations in [the transcription](fosbol_2011_sle.csv) were checked against rendered Zotero PDF pages 3–5, printed pages 5090–5092. Table 1 has 48 rows (12 ice, 24 hexahydrate, 7 hemihydrate, 5 anhydrous), Table 2 has 14 ice rows, and Table 3 has 17 ice and 7 hexahydrate rows. Panel and row identify the printed cell group. Unreported standard deviations are blank. The two rows at 0.619 PZ retain their individual measurements. Table 3 right-panel row 8 prints **+0.25 °C**, ice, 0.2494 AMP and 0.0375 PZ by mass. The analysis retains the printed sign and reports the exclusion separately. The CSV records both footnotes, source keys and PDF hash. [Fosbøl et al., §§2–3 and Tables 1–3](https://doi.org/10.1021/je200959m)

The liquid model follows the [reviewed Stage 0 calculation](../pz-stage0/README.md). The fixed Paper 1 shared base and A12 PZ endpoint supply all aqueous PZ parameters. The AMP binary uses frozen Paper 1 AMP Fit A. The blend joins these endpoints using the [existing blend assembly](../low-hanging-checks/run.py), with Wolbach–Sandler unlike-amine cross-association and zero AMP–PZ dispersion interaction. Charge balancing of the reference dilution includes the +2 charge of diprotonated PZ. At 293.15 K and 0.20 mass fraction of either amine, the blend reproduces the corresponding binary activities to numerical precision. Unloaded solutions admit water autoionization and the protonation equilibria of the present amines. Loaded PZ includes all eight A12 aqueous reactions. Reaction laws are extrapolated into the freezing region with their coefficients fixed.

## Dissolution constants and phase checks

At each Table 1 PZ-solid observation, a native calculation with zero solid amount and ln K = 0 gives ln Q in the source convention. Equal-weight least squares fits ln Q to a + b/T, with T in K. All laws use the Stage 0 raw mole-fraction infinite-dilution reference for PZ and the pure-liquid water reference. Solid and solution pressures are both 100 kPa, giving zero pressure correction. For ice, a 273.15 K pure-water anchor and constant fusion enthalpy of 6.01 kJ/mol fix the law independently of the mixture data. This is the Stage 0 approximation to ice Ih fusion. [IAPWS ice Ih release](https://iapws.org/public/documents/S1atB/Ice-Rev2009.pdf)

| Solid | Dissolved formula per mol solid | a | b (K) | Fit rows |
|---|---|---:|---:|---:|
| Ice | H₂O | 2.64630 | −722.84 | 0 |
| PZ·6H₂O | PZ + 6 H₂O | 29.72579 | −9043.39 | 24 |
| PZ·½H₂O | PZ + 0.5 H₂O | −10.83918 | 5141.39 | 7 |
| PZ | PZ | −11.26094 | 5495.84 | 5 |

A third hexahydrate coefficient, multiplying ln(T/313.15 K), reduces fitted temperature MAE from 1.35 to 1.26 K and leave-one-composition-out MAE from 1.48 to 1.43 K. Fosbøl §3 estimates scatter of order 0.1–1 K in concentrated solutions and up to 2 K at difficult compositions. We retained the two-coefficient law for extrapolation. [The fit comparison](summary.json) retains both sets of coefficients and individual holdouts. Temperature residuals in the tables below use the full Table 1 fit.

| Free-solid test, w(PZ) | Temperature (K) | Sole precipitate | Amount (mol per kg initial mixture) |
|---:|---:|---|---:|
| 0.02 | 272.09 | Ice | 21.919 |
| 0.30 | 310.34 | PZ·6H₂O | 0.283 |
| 0.67 | 322.31 | PZ·½H₂O | 0.098 |
| 0.82 | 349.87 | PZ | 0.166 |

All four native solves had all four solid amounts free at 0.5 K below the predicted liquidus. Only the expected solid had positive amount. Its saturation index was zero within solver precision, the three others were undersaturated, and the PZ and water balances closed within 0.000001 mol on the 1 kg feed. The hemihydrate test exercises the wheel's fractional coefficient directly. [Amounts, indices and balance residuals](summary.json)

| Unloaded transition | Calculated w(PZ) | Calculated T (°C) | Published comparison |
|---|---:|---:|---|
| Ice / hexahydrate, eutectic E1 | 0.04383 | −1.56 | Fosbøl §3.1 gives 0.042 and −1.00 °C |
| Hexahydrate / hemihydrate, eutectic E2 | 0.61629 | 35.91 | Change near 0.61, earlier thermal work near 33 °C |
| Hemihydrate / anhydrous, peritectic P1 | 0.77720 | 68.79 | Change near 0.71, earlier thermal work near 58 °C |
| Pure PZ melting | 1.00000 | 114.17 | 111–111.4 °C cited in the introduction |

Fosbøl §3.1 describes E2 as a eutectic and notes uncertainty over the hydrate identity near 0.59–0.65 PZ mass fraction. We kept the published Table 1 phase assignments. The pure-PZ extrapolation gives 387.32 K, about 3 K above the cited melting temperatures. The last Table 1 measurement has w(PZ) = 0.8977. [Fosbøl et al., introduction and §3.1](https://doi.org/10.1021/je200959m)

## Source comparisons

Each error is calculated minus observed temperature, in K. The assigned column solves saturation of the listed solid. The liquidus column solves for the first of all admissible solids to saturate on cooling. Both columns give **MAE / signed bias**. The phase count gives agreement between the first predicted solid and the listed solid or comparison region. [Per-observation predictions](results.csv)

| Source and role | Solid | Rows | Assigned MAE / bias (K) | Liquidus MAE / bias (K) | Phase matches |
|---|---|---:|---:|---:|---:|
| Fosbøl T1, prediction | Ice | 12 | 0.16 / −0.16 | 0.16 / −0.16 | 12 |
| Fosbøl T1, fitted | Hexahydrate | 24 | 1.35 / −0.01 | 1.35 / −0.01 | 24 |
| Fosbøl T1, fitted | Hemihydrate | 7 | 1.78 / −0.01 | 1.44 / +0.33 | 6 |
| Fosbøl T1, fitted | Anhydrous | 5 | 2.16 / 0.00 | 2.16 / +1.31 | 2 |
| Hilliard, held-out DSC | Ice region | 1 | 4.14 / −4.14 | 4.14 / −4.14 | 1 |
| Hilliard, held-out DSC | Hexahydrate region | 34 | 4.28 / −4.15 | 4.25 / −4.12 | 32 |
| Hilliard, held-out DSC | Hemihydrate region | 4 | 3.13 / +2.47 | 3.13 / +2.47 | 4 |
| Hilliard, held-out DSC | Anhydrous region | 6 | 1.88 / −0.67 | 2.78 / +1.30 | 0 |
| Fosbøl T2, AMP binary prediction | Ice | 14 | 0.89 / +0.03 | 0.89 / +0.03 | 14 |
| Fosbøl T3, blend prediction | Ice, all | 17 | 1.98 / −1.98 | 6.27 / +5.94 | 5 |
| Fosbøl T3, blend prediction | Ice, flag excluded | 16 | 1.22 / −1.22 | 5.71 / +5.36 | 5 |
| Fosbøl T3, blend prediction | Hexahydrate | 7 | 7.68 / +7.68 | 7.68 / +7.68 | 7 |
| Fosbøl T3, blend prediction | Both, all | 24 | 3.64 / +0.84 | 6.68 / +6.45 | 12 |
| Fosbøl T3, blend prediction | Both, flag excluded | 23 | 3.19 / +1.49 | 6.31 / +6.07 | 12 |

Hilliard heated the samples at 5 °C/min and used peak maxima (§5.3, PDF pp. 144–150). The held-out comparisons retain all 45 Appendix I.1 rows, including the pure-water reading of +4.14 °C. The four regions use Fosbøl’s composition boundaries (0.04, 0.61 and 0.71). Hilliard did not identify a separate hemihydrate. The CSV also preserves Stage 0's three-region grouping from Hilliard Fig. 5.3-3. Among Stage 0’s 30 hydrate observations, the 22 below 0.52 PZ mass fraction lie 5.38 K above the model on average, versus 1.20 K for the eight above 0.52. The held-out data support a low-to-intermediate concentration DSC offset. The high-PZ results include a misplaced model peritectic and do not support a uniform heating-rate correction. [Hilliard transcription and source keys](../pz-stage0/hilliard_2008_pz_sle.csv) · [Fosbøl et al., §3.1](https://doi.org/10.1021/je200959m)

### AMP–PZ interaction sensitivity

The following diagnostic varies only the neutral AMP–PZ dispersion interaction. The benchmark prediction uses zero. Each cell gives **liquidus MAE / bias** in K. Even the negative perturbation predicts hexahydrate too early in many of the measured ice solutions. [Per-row diagnostic results](results.csv)

| k(AMP,PZ) | Ice, 17 rows | Ice, 16 unflagged | Hexahydrate, 7 rows |
|---:|---:|---:|---:|
| −0.05 | 4.86 / +4.39 | 4.41 / +3.91 | 5.81 / +5.81 |
| 0 | 6.27 / +5.94 | 5.71 / +5.36 | 7.68 / +7.68 |
| +0.05 | 7.79 / +7.61 | 7.13 / +6.95 | 9.56 / +9.56 |

## Loaded PZ and Freeman's room-temperature observations

Freeman §2.2 defines loading as mol CO₂ per mol alkalinity with two equivalents per mole of PZ. Stocks use moles of analytical PZ per kg water before adding CO₂. The curves hold total CO₂ in the reacting liquid and compute saturation of PZ·6H₂O at fixed pressure. At 8 m the 20 °C boundary is **0.290** versus Freeman’s approximate **0.25**. At the reported loading the prediction is **24.60 °C**, 4.60 K high. The unloaded 20 °C solubility is **13.36 wt% / 1.79 m**, versus Freeman’s **14 wt% / 1.9 m**. The model eutectic E2 is **18.65 m / 61.63 wt%**, versus Freeman’s approximate **19 m / 60 wt%**. These are independent comparisons to the prose in §3.1. [Freeman et al., §§2.2 and 3.1, pp. 120–121](https://doi.org/10.1016/j.ijggc.2009.10.008)

The 10 m prediction crosses 20 °C at loadings **0.292** and **0.319** (reaching **21.15 °C** at loading `0.325`). At fixed 20 °C from loading 0.30 to 0.35, ln a(PZ) increases by 0.185 and 6 ln a(water) increases by 0.386. Their sum raises the hexahydrate saturation index from −0.045 to +0.203 decades, accounting for the return above 20 °C. This turn upward is a **qualitative disagreement** with Freeman et al. (2010), Fig. 1 (p. 121), which shows the measured 10 m lean-side PZ·6H₂O transition continuing downward to near 0 °C around loading 0.33 (visual read; Freeman’s prose gives no numerical 10 m table). The rise is therefore a real single-liquid A12 model defect at high loading/concentration rather than an observed re-entrant hexahydrate boundary. These curves concern the lean-side solid only. Rich CO₂-bearing solids, gas-phase partitioning and liquid–liquid stability would be needed to interpret a full absence-of-precipitation envelope. [Predicted curves, loadings 0–0.40](sle_curves.csv)

## Reproduction

From the repository root, use the immutable epcsaft 0.1.2 wheel at commit `38fba6d4`. The runner verifies the wheel archive and installed bytes against the lock. It expands the Stage 0 inputs in a temporary directory.

```bash
AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1 uv run --locked python analyses/amines/results/prototype/pz-fosbol-sle/run.py
```
