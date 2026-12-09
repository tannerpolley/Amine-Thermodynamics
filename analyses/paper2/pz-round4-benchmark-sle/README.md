# Stage 1 PZ Round 4 pressure and liquidus benchmark

This analysis evaluates the selected [11-coordinate Stage 1 PZ endpoint](../../pz/results/reported/extension-4/fit.json.gz) for Paper 2. It uses the locked ePC-SAFT 0.1.2 wheel at Engine commit `38fba6d4`. The packet contains all 11 fitted coordinates, bounds, conditional standard errors, source hashes, solid laws, and the 3,893-parent stability census summary. It references the full liquid parameter and reaction declaration by its repository path and SHA-256. [Wave 2 packet](packet_pz_round4.json) · [Round 4 solid laws](round4_solid_laws.json)

## Pressure comparisons

The [Wave 1 pressure evaluator](../pz-heldout-benchmark/README.md) supplies the campaign definitions, source conversions, native bubble-point solves, and acceptance criteria. All three liquid models keep HPZCOO in the liquid. The 452 source rows give 611 pressure entries, including two quantities per Xu and Rochelle row. The ledger preserves Kamps source row 8 with its observed precipitate and excludes it from pressure scoring. The reproduced pressures are local bubble states. The hot Xu and Rochelle data probe reaction-law extrapolation, and their CO₂ partial pressures are derived from total pressure. Ten Hilliard D.2 PZ partial pressures share campaign provenance with the Hilliard D.5 CO₂ calibration.

Round 4 and the zero-descent anchor inherit two December stability cuts at the stock composition of Kamps source row 68. The model set the cut pressures, and the objective included zero Kamps pressure residuals. Round 4 added stability cuts only at synthetic-grid or calibration parents. Treat the Kamps pressure comparison as having prior exposure to its stability conditions. The Round 4 census retains three liquid and two vapor descents among 3,893 parent states. The anchor had zero descents within that same search coverage. [Stage 1 campaign and census methods](../../pz/README.md)

Pressure AARD and signed bias are the mean absolute and signed relative errors. RMSE is in Pa and log RMSE uses log₁₀(calculated/observed). The packet retains exact metrics, denominators, and counts unscored due to either source exclusion or solver refusal. Yi's Table 3 values are eNRTL correlation AARDs on the listed sets. Its Hilliard AARD refers to loaded D.5 CO₂ partial pressure. It rejected the Kamps campaign. [Yi et al., Table 3](https://doi.org/10.1016/j.seppur.2024.127924)

Each model cell gives AARD (%) / signed bias (%) / RMSE (Pa) / log₁₀ RMSE. All three models scored 610 pressure entries and had zero solver refusals.

| Campaign and quantity | Scored / unavailable, each | A12 | Round 4 | Anchor | Yi AARD (%) |
|---|---:|---:|---:|---:|---:|
| Ermatchkov 2006 · CO₂ partial | 52 / 0 | 21.94 / +7.82 / 9,231.51 / 0.1114 | 15.61 / -6.88 / 6,166.08 / 0.1039 | 26.90 / -22.14 / 8,398.74 / 0.1686 | 7.8 |
| Derks 2005 · CO₂ partial | 58 / 0 | 30.28 / +18.44 / 7,713.69 / 0.1429 | 30.29 / +12.90 / 10,044.20 / 0.1443 | 26.10 / -5.52 / 11,860.96 / 0.1437 | 27.9 |
| Xu and Rochelle 2011 · total | 159 / 0 | 37.40 / +17.23 / 699,940.85 / 0.1818 | 24.29 / -0.55 / 386,146.98 / 0.1363 | 24.37 / -4.64 / 373,931.92 / 0.1464 | — |
| Xu and Rochelle 2011 · derived CO₂ partial | 159 / 0 | 70.27 / +44.31 / 670,290.05 / 0.2901 | 44.31 / +12.86 / 369,467.97 / 0.2134 | 42.68 / +5.58 / 358,266.10 / 0.2229 | 22.3 |
| Kamps 2003 · total | 94 / 1 | 42.52 / -40.26 / 2,802,664.68 / 0.3742 | 50.21 / -48.99 / 2,981,990.66 / 0.3832 | 52.97 / -52.50 / 3,037,090.11 / 0.4060 | Rejected |
| Hartono 2021 · CO₂ partial | 28 / 0 | 10.17 / +0.36 / 784.08 / 0.0549 | 13.04 / -3.59 / 1,037.30 / 0.0720 | 18.66 / -16.68 / 1,816.53 / 0.1287 | 7.8 |
| Hartono 2021 · total | 14 / 0 | 33.32 / +33.32 / 202,483.01 / 0.1301 | 13.05 / +8.66 / 75,513.73 / 0.0620 | 10.53 / -0.33 / 81,601.57 / 0.0537 | 20.4 |
| Hilliard D.2 · PZ partial | 46 / 0 | 78.32 / -78.32 / 4.22 / 1.0309 | 78.35 / -78.35 / 4.22 / 1.0320 | 78.35 / -78.35 / 4.22 / 1.0320 | — |

## Unloaded SLE

The [Fosbøl benchmark](../../amines/results/prototype/pz-fosbol-sle/README.md) fits equal-weight log activity products at 100 kPa at the Table 1 temperatures and PZ mass fractions. Round 4 refits the two coefficients of ln K = a + b/T for each PZ solid. The ice law keeps the same 273.15 K pure-water anchor and 6.01 kJ/mol constant fusion enthalpy used in the benchmark's IAPWS-06 approximation. The fit standard errors use the residual variance in ln Q and are conditional on the liquid model and equal-weight independent rows. The law file specifies each molecular formula and the raw mole-fraction standard state. [Fosbøl et al., §3.1 and Table 1](https://doi.org/10.1021/je200959m)

The assigned-solid temperature solves saturation of the source solid. The liquidus temperature uses the first of the four declared solids to saturate on cooling. The 107-row ledger covers 48 Fosbøl Table 1 rows, 14 Table 2 AMP–water rows using frozen AMP Fit A, and 45 held-out Hilliard App. I.1 DSC rows. Fosbøl Table 3 concerns the AMP–PZ blend and belongs to the blend study. Hilliard's phase regions use Fosbøl's composition boundaries, including the hemihydrate region, which Hilliard did not identify directly. The Hilliard comparison keeps the reported 5 °C/min DSC heating results and makes no lag correction. The A12 comparator for these unloaded results uses the Paper 1 shared liquid base in the original Fosbøl analysis. [Unloaded result ledger](unloaded_sle.csv) · [Hilliard source transcription](../../amines/results/prototype/pz-stage0/hilliard_2008_pz_sle.csv)

The model correlations change by less than 0.01 K in the displayed Hilliard liquidus MAE and in the Fosbøl Table 1 phase-region comparisons. In the native free-solid checks, each expected solid precipitated alone at 0.5 K below the predicted liquidus. The maximum absolute PZ or water balance error was 7.11 × 10⁻¹⁵ mol/kg initial mixture against the 10⁻⁶ mol/kg criterion.

| Solid | Fit rows | A12 a / b (K) | Round 4 a / b (K) | Round 4 SE of a / b (K) |
|---|---:|---:|---:|---:|
| Ice | 0 | 2.646300 / -722.837 | 2.646300 / -722.837 | Fixed |
| PZ·6H₂O | 24 | 29.725785 / -9043.389 | 29.742643 / -9049.253 | 1.209906 / 367.654 |
| PZ·½H₂O | 7 | -10.839182 / 5141.386 | -10.840635 / 5141.877 | 1.013969 / 320.194 |
| Anhydrous PZ | 5 | -11.260942 / 5495.845 | -11.261916 / 5496.200 | 0.972012 / 333.664 |

In the table below, each assigned and liquidus entry gives MAE, signed bias, and RMSE in K. Bias is calculated minus observed temperature.

| Source and solid region | Rows | A12 assigned / liquidus | Round 4 assigned / liquidus | Phase matches, each |
|---|---:|---:|---:|---:|
| Fosbøl T1 · Ice | 12 | 0.16, -0.16, 0.23 / 0.16, -0.16, 0.23 | 0.16, -0.16, 0.23 / 0.16, -0.16, 0.23 | 12 |
| Fosbøl T1 · Hexahydrate | 24 | 1.35, -0.01, 1.75 / 1.35, -0.01, 1.75 | 1.35, -0.01, 1.75 / 1.35, -0.01, 1.75 | 24 |
| Fosbøl T1 · Hemihydrate | 7 | 1.78, -0.01, 1.96 / 1.44, +0.33, 1.60 | 1.78, -0.01, 1.96 / 1.44, +0.33, 1.60 | 6 |
| Fosbøl T1 · Anhydrous PZ | 5 | 2.16, -0.00, 2.34 / 2.16, +1.31, 2.62 | 2.16, -0.00, 2.34 / 2.16, +1.31, 2.62 | 2 |
| Hilliard I.1 · Ice region | 1 | 4.14, -4.14, 4.14 / 4.14, -4.14, 4.14 | 4.14, -4.14, 4.14 / 4.14, -4.14, 4.14 | 1 |
| Hilliard I.1 · Hexahydrate region | 34 | 4.28, -4.15, 5.08 / 4.25, -4.12, 5.04 | 4.28, -4.15, 5.08 / 4.25, -4.11, 5.04 | 32 |
| Hilliard I.1 · Hemihydrate region | 4 | 3.13, +2.47, 4.00 / 3.13, +2.47, 4.00 | 3.13, +2.47, 4.00 / 3.13, +2.47, 4.00 | 4 |
| Hilliard I.1 · Anhydrous region | 6 | 1.88, -0.67, 1.99 / 2.78, +1.30, 3.42 | 1.88, -0.67, 1.99 / 2.78, +1.30, 3.42 | 0 |
| Hilliard I.1 · All | 45 | 3.85, -3.09, 4.67 / 3.95, -2.81, 4.75 | 3.85, -3.09, 4.67 / 3.95, -2.81, 4.75 | 37 |
| Fosbøl T2 · AMP–water ice | 14 | 0.89, +0.03, 1.60 / 0.89, +0.03, 1.60 | 0.89, +0.03, 1.60 / 0.89, +0.03, 1.60 | 14 |

The model reaches the hydrate maximum at the stoichiometric composition, about 44.35 wt% PZ. The P1 peritectic remains displaced by about 7 wt% PZ from the reported phase change.

| Transition | A12 | Round 4 | Published comparison |
|---|---:|---:|---|
| 20 °C solubility | 13.36 wt% / 1.791 mol/kg water | 13.37 wt% / 1.792 mol/kg water | 14 wt% / 1.9 mol/kg water (Freeman §3.1) |
| E1 eutectic | 4.38 wt% / -1.56 °C | 4.38 wt% / -1.55 °C | 4.2 wt% / −1.00 °C (Fosbøl §3.1) |
| Hexahydrate maximum | 44.35 wt% / 41.69 °C | 44.35 wt% / 41.69 °C | 43.56 wt% / 45.6 °C (highest observed hydrate point, Fosbøl Table 1) |
| E2 eutectic | 61.63 wt% / 35.91 °C | 61.63 wt% / 35.91 °C | About 61 wt% (Fosbøl §3.1), about 33 °C (earlier work, Fosbøl Fig. 1); about 60 wt% / 19 mol/kg (Freeman §3.1) |
| P1 peritectic | 77.72 wt% / 68.79 °C | 77.72 wt% / 68.79 °C | About 71 wt% (Fosbøl §3.1), about 58 °C (earlier work, Fosbøl Fig. 1) |

## Freeman loaded SLE

The 8 and 10 mol/kg-water curves hold analytical CO₂ in one liquid at 100 kPa. Loading is mol CO₂ per mol alkalinity, with two alkalinity equivalents per mol PZ. Each lean marker has an independent hexahydrate saturation calculation at its digitized loading. The four rich markers describe liquid limits on the branch associated with H⁺PZCOO⁻·H₂O, whose law is undeclared. The ledgers keep their coordinates and status. The loaded comparison uses Round 4's refitted laws and the Wave 1 A12 benchmark's frozen Fosbøl laws for both A12 and the zero-descent anchor. The anchor curve is a sensitivity to the liquid model with the same solid laws as A12. The Round 4 curve combines the new liquid model and solid refit. The loaded curves at subfreezing temperatures extrapolate the solution and reaction laws. [Freeman et al., §§2.2 and 3.1, Fig. 1](https://doi.org/10.1016/j.ijggc.2009.10.008) · [Digitized source and QA overlay](../pz-heldout-benchmark/README.md#freeman-loaded-liquidus)

Each model cell gives MAE / signed bias / RMSE / error at the highest observed lean loading, in K. The highest lean loadings are 0.31349 at 8 mol/kg and 0.33096 at 10 mol/kg.

| PZ mol/kg water | Lean points, each | A12 | Round 4 | Anchor |
|---:|---:|---:|---:|---:|
| 8 | 8 / 8 | 6.05 / +5.10 / 9.10 / +18.03 | 5.02 / +1.73 / 6.80 / +13.44 | 5.46 / +2.32 / 7.55 / +15.14 |
| 10 | 8 / 8 | 6.24 / +5.08 / 9.45 / +19.91 | 4.88 / +1.58 / 6.51 / +13.22 | 5.39 / +2.28 / 7.40 / +15.36 |

Round 4's hexahydrate saturation temperature decreases at each of the sampled loadings from 0 to 0.46 for both stocks. At the latest lean marker the model remains 13.44 K warm at 8 mol/kg and 13.22 K warm at 10 mol/kg. Each model's four rich liquid limits are retained without a predicted rich transition temperature.

The loaded grid includes 240 cases per model. For Round 4 and the anchor, 125 cases have a returned temperature and 115 have the same sign at the 232 and 395 K saturation bracket ends. For A12 the counts are 105 and 135. The A12 ledger retains the two initial numerical refusals recovered by the existing equivalent-root check.

Three 10 mol/kg calls had elevated log-saturation residuals. Temperature probes showed switching between native liquid solutions with distinct packing fractions, despite liquid equilibrium residuals below 10⁻¹². Starting the native solver from the locally continuous denser solution and bracketing within 0.002 K recovered the following hexahydrate roots. Hexahydrate governs at the two anchor returns. The largest temperature shift was 0.00092 K, below the 0.01 K reporting precision and Freeman's approximately 0.18 K per raster pixel. The ledgers preserve the original evaluator temperatures and residuals.

| Model and calculation | Loading | Evaluator T (K) | Evaluator ln(Q/K) | Same-liquid root (K) | Same-liquid ln(Q/K) |
|---|---:|---:|---:|---:|---:|
| Round 4 · Freeman lean marker | 0.26663 | 293.29581790 | +1.016 × 10⁻⁵ | 293.29589230 | −7.04 × 10⁻¹³ |
| Anchor · hexahydrate grid | 0.24000 | 296.09943331 | −1.155 × 10⁻⁴ | 296.09857020 | +1.31 × 10⁻¹³ |
| Anchor · declared-solids liquidus grid | 0.24000 | 296.09948986 | −1.231 × 10⁻⁴ | 296.09857020 | +1.31 × 10⁻¹³ |

## Replay

Run from the repository root with the locked wheel installed. Use distinct output directories to verify replay with a byte comparison. The pressure work reuses the benchmark's per-state cache for the two Xu pressure outputs. The solid fit, free-solid balance calculation, and saturation root solver reuse the native Fosbøl workflow.

```bash
study=analyses/paper2/pz-round4-benchmark-sle
replay=$(mktemp -d)
PYTHONPATH=.:src OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 AGENT_HEAVY_CORES=3 \
  agent-heavy uv run --no-sync python "$study/run.py" --output "$replay"
for file in "$replay"/*; do
  cmp "$file" "$study/${file##*/}" || exit 1
done
PYTHONPATH=.:src uv run --no-sync python "$study/plot.py" \
  --output "$replay/pz-round4-closeout.png"
```
