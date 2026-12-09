# Paper 2 unified parameter packet

The signed version 1 JSON packet collects **11 selected solvent arms**, two fitted comparisons, and two Jou diagnostic systems on ePC-SAFT 0.1.2 (Engine commit `38fba6d4`). The frozen Paper 1 fits and PAS′ come from the single-amine assembler. The PZ-containing blends use the selected 11-coordinate PZ Round 4 foundation. The as-built integration, including the standalone PZ duty, is ready for independent review. [Signed packet](paper2_packet.json) · [SHA-256](paper2_packet.json.sha256) · [Comparison CSV](paper2_packet.csv) · [Reviewed inputs](reviewed_inputs.json)

## Stripper duty

The equilibrium screen uses a 40 °C absorber at 5 kPa CO₂, stripper lean exits at 10 kPa CO₂, and a 10 K cross-exchanger approach on the unloaded solvent mass basis. Each cell gives **desorption / sensible heat / water vaporization / total** in GJ/t CO₂. Rows rank by 110 °C total. Duty TPD counts are resolved descents / tested parents at the indicated duty stock. A clear screen means zero descents in the finite trial set. [#464 method](../../amines/results/prototype/epcsaft-high-t-caloric-reaction-unlock/README.md)

| Selected arm (unloaded wt%) | 110 °C | 120 °C | 130 °C | Duty TPD |
|---|---:|---:|---:|---|
| AMP Fit A (30) | 1.569 / 0.676 / 0.321 / **2.565** | 1.578 / 0.632 / 0.269 / **2.480** | 1.567 / 0.603 / 0.234 / **2.404** | Clear 0/7 |
| MEA + MDEA three-pair (15/35) | 1.610 / 0.708 / 0.279 / **2.596†** | 1.607 / 0.622 / 0.257 / **2.487†** | 1.588 / 0.565 / 0.247 / **2.399†** | Conditional 1/13 |
| DEA + MDEA zero fit (15/35) | 1.588 / 0.800 / 0.299 / **2.686** | 1.585 / 0.751 / 0.250 / **2.586** | 1.552 / 0.720 / 0.218 / **2.490** | Clear 0/13 |
| CESAR1 C4-heat (26.6/12.8) | 1.861 / 0.434 / 0.455 / **2.750** | 1.898 / 0.394 / 0.357 / **2.649** | 1.899 / 0.371 / 0.284 / **2.555** | Clear 0/27 |
| MEA + AMP zero fit (15/15) | 1.659 / 0.750 / 0.357 / **2.766** | 1.683 / 0.656 / 0.306 / **2.646** | 1.690 / 0.592 / 0.271 / **2.553** | Clear 0/13 |
| MEA PAS′ (30) | 1.850 / 0.649 / 0.294 / **2.793** | 1.865 / 0.538 / 0.253 / **2.656** | 1.864 / 0.469 / 0.224 / **2.557** | Clear 0/7 |
| MEA P0 (30) | 1.804 / 0.675 / 0.345 / **2.823** | 1.824 / 0.551 / 0.301 / **2.677** | 1.830 / 0.475 / 0.270 / **2.574** | Clear 0/7 |
| PZ Round 4 (30.1) | 1.823 / 0.553 / 0.499 / **2.876** | 1.905 / 0.469 / 0.406 / **2.779** | 1.964 / 0.418 / 0.332 / **2.714** | Clear 0/7 |
| DEA Fit A (30) | 1.591 / 0.997 / 0.323 / **2.911** | 1.608 / 0.923 / 0.268 / **2.800** | 1.607 / 0.874 / 0.228 / **2.710** | Clear 0/7 |
| MDEA Fit A (50) | 1.499 / 1.102 / 0.357 / **2.958** | 1.468 / 1.066 / 0.303 / **2.837** | 1.390 / 1.044 / 0.268 / **2.702** | Clear 0/7 |
| MDEA + PZ M0 (45/5) | 1.599 / 1.088 / 0.354 / **3.041** | 1.638 / 0.991 / 0.305 / **2.934** | 1.643 / 0.918 / 0.274 / **2.835** | Clear 0/7 |

† All three MEA + MDEA totals share the 40 °C rich absorber parent with a resolved shallow descent of −0.000353 RT. The full census finds 114/301 descents. DEA + MDEA gives 0/301, and MEA + AMP 0/943 across all three Choi stocks, including 0/39 duty parents. CESAR1 gives 0/1,637 available searches with ten unavailable at the Li 160 °C conditions. MDEA + PZ M0 gives 0/523 overall. [Non-PZ blend census](../nonpz-blends/README.md) · [CESAR1 census](../cesar1-round4/README.md) · [MDEA + PZ census](../mdeapz-round4/README.md)

Extended evaluation uses the 500 K water ideal-gas heat capacity, AMP and PZ Joback heat capacities, and a 423.15 K organic-reaction execution window. The 130 °C values carry donor reaction-law extrapolation. For PZ, all five organic reactions at 403.15 K exceed their 395 K retained upper bound. The PZ stock is exactly 5 mol/kg water. The largest absolute PZ partial-pressure target error is 0.000130 Pa. [PZ duty CSV](pz_round4_duty.csv) · [PZ endpoint and solids ledger](pz_round4_duty.json) · [PZ native trial, bubble and caloric details](pz_round4_duty_details.json.gz)

| Comparison arm | Total at 110 / 120 / 130 °C (GJ/t CO₂) | Duty / wider TPD |
|---|---:|---|
| CESAR1 C5-dicarb | 2.746 / 2.645 / 2.551 | 0/27 duty, 0/1,637 available overall |
| MDEA + PZ M2 | 2.842 / 2.706 / 2.560 | 0/7 original duty, 0/14 two-factor duty, 26/523 overall |

## Pressure and calorimetry benchmarks

AARD is the mean absolute relative deviation. Partial and total pressure retain their own cohort definitions. Published correlation scores remain distinct from whole-campaign predictions on the available observations.

### Frozen and non-PZ systems

| System | Pressure cohort and role | AARD (%) |
|---|---|---:|
| AMP Fit A | Hartono 2020 Table 4 CO₂ partial (109 rows), hot total (53 rows) | 28.40, 10.88 |
| MEA P0 / PAS′ | Canonical mixed assessment and development inventory (369/441 scored) | 34.68 / 31.19 |
| DEA Fit A | Kennard–Meisen pressure proxy (156 rows), Lawson 394 K held out (7 rows) | 124.20, 8.74 |
| MDEA Fit A | Kuranov 413 K total pressure held out (11 rows) | 4.74 |
| MEA + MDEA | Austgen Table III three-pair correlation (16 rows) | 24.15 |
| DEA + MDEA | Austgen Table IV zero-fit prediction (16 rows) | 17.96 |
| MEA + AMP | Choi Table 3 zero fit (9/21, 15/15 and 21/9 wt%) | 27.47, 41.25, 104.95 |
| MEA + AMP | Choi 21/9 sensitivity omitting the measured 0.025 kPa point (22 rows) | 25.14 |

The Jou S1 and S2 receipts retain the nine unresolved high-loading cases and their continuation outcomes under `diagnostics["463-jou"]`. [Frozen pressure and Jou ledger](../packet-and-salting-out/README.md) · [Non-PZ pressure ledger](../nonpz-blends/vle_metrics.csv)

The frozen AMP arm gives 17.0% AARD on 50 held-out Morlando incremental heats. DEA Fit A gives 26.2% on the 139 Arcis heats at 322.5 K and 62.7% on the 105 higher-loading heats at 372.9 K. The hot DEA comparison remains conditional on the source heat denominator. At 422.04 K, MDEA gives 3.72% AARD under the Merkley half-loading convention and 13.57% under the alternative loading interpretation. [AMP calorimetry](../../amines/results/prototype/amp-stripper-extension/README.md) · [DEA calorimetry](../../amines/results/prototype/dea-stripper-extension/README.md) · [MDEA high-temperature replay](../../amines/results/prototype/epcsaft-high-t-caloric-reaction-unlock/README.md)

### PZ Round 4 versus A12

| Campaign and pressure basis | Role | Scored/requested | A12 AARD (%) | Round 4 AARD (%) |
|---|---|---:|---:|---:|
| Hilliard D.5 CO₂ partial | Calibration | 62/62 | 19.16 | 20.72 |
| Ermatchkov 2006 CO₂ partial | Held out | 52/52 | 21.94 | 15.61 |
| Derks 2005 CO₂ partial | Held out | 58/58 | 30.28 | 30.29 |
| Xu and Rochelle total | Held out, hot extrapolation | 159/159 | 37.40 | 24.29 |
| Xu and Rochelle derived CO₂ partial | Held out, hot extrapolation | 159/159 | 70.27 | 44.31 |
| Hartono 2021 CO₂ partial | Held out | 28/28 | 10.17 | 13.04 |
| Hartono 2021 total | Held out | 14/14 | 33.32 | 13.05 |
| Kamps 2003 total | Stability-stock exposure | 94/95 | 42.52 | 50.21 |
| Hilliard D.2 PZ partial | Partly shared calibration campaign | 46/46 | 78.32 | 78.35 |

Round 4 and the stability anchor inherit two December cuts at the Kamps row 68 stock. The cut pressures were model-determined, and the objective used zero Kamps pressure residuals. Kamps row 8 retains the reported precipitate and is excluded from pressure scoring. The 3,893-state census has five resolved descents. Three liquid descents occur at 313.15 K, 5.07 mol PZ/kg water and loading 1.60–1.64 mol CO₂/mol PZ, with a deepest value of −0.003026 RT. The other two are vapor descents under the imposed 100 kPa at Ermatchkov NMR conditions. [Stage 1 calibration and TPD](../../pz/README.md) · [W5 pressure cohorts](../pz-round4-benchmark-sle/README.md#pressure-comparisons)

### PZ-containing blends

| CESAR1 observable | Role | Rows | C4-heat AARD (%) | C5-dicarb AARD (%) |
|---|---|---:|---:|---:|
| Hartono 2021 CO₂ partial | Calibration | 43 | 23.53 | 23.67 |
| Hartono 2013 unloaded total | Calibration | 36 | 1.14 | 1.14 |
| Hartono 2021 heat | Calibration | 44 | 13.99 | 13.89 |
| Hartono 2021 CESAR1 total | Calibration campaign | 79 | 24.55 | 24.35 |
| Brúder CO₂ partial | Held out | 49 | 36.86 | 36.83 |
| Morlando total | Held out, in-range cohort | 236 | 16.66 | 16.55 |
| Morlando heat | Held out | 128 | 18.58 | 18.51 |
| Tong total | Held out | 99 | 36.69 | 36.57 |
| Li CO₂ partial | Held out, in-range cohort | 58 | 36.36 | 36.32 |

C4-heat is the selected CESAR1 arm. Relative to matched A12 C4-heat, Brúder drops from 48.90% to 36.86%, Morlando total pressure from 18.62% to 16.66%, and Li from 62.48% to 36.36%. The extra C5 parameter has conditional SE 0.114 for a coefficient of 0.022 and gives only a 0.058% decrease in joint objective. [CESAR1 matched comparisons and calorimetry](../cesar1-round4/README.md)

| MDEA + PZ pressure cohort | Scored/requested | Round 4 M0 zero fit (%) | Round 4 M2 (%) | M2 role |
|---|---:|---:|---:|---|
| Kamps total | 10/10 | 39.11 | 41.23 | Correlation |
| Bishnoi CO₂ partial | 13/13 | 77.78 | 24.52 | Correlation |
| Derks CO₂ partial | 84/100 | 17.97 | 51.28 | Strictly held out |

M0 improves Derks transfer from 77.90% on A12 and is selected for its lower held-out error and clear sampled liquid envelope. The fitted M2 comparison gives lower screening duty and better Bishnoi correlation, with weaker Derks transfer and 26 wider-envelope liquid descents. Round 4 removes the historical 40 °C, 0.50 loading descent at 100 kPa for both arms. [MDEA + PZ comparison and source roles](../mdeapz-round4/README.md)

## Four-solid liquidus and crystallization

The solid basis contains ice, PZ·6H₂O, PZ·½H₂O and anhydrous PZ. The room-temperature rich precipitate H⁺PZCOO⁻·H₂O is outside that basis. This limits interpretations of loaded, rich-side solubility.

| Benchmark or condition | Round 4 result |
|---|---|
| Fosbøl Table 1, PZ–water | Assigned MAE 0.16 K (ice, fixed law), 1.35 K (hexahydrate), 1.78 K (hemihydrate) and 2.16 K (anhydrous). Four native free-solid checks admit the expected solid. |
| Fosbøl Table 2, AMP–water | Ice-onset prediction MAE 0.89 K with frozen AMP Fit A. |
| Fosbøl Table 3, unloaded CESAR1 | Coupled calibration block using assigned solid affinities. First-solid MAE 1.41 K for C4-heat and 1.42 K for C5-dicarb over 24 rows. |
| Hilliard App. I.1, held-out DSC | 45-row liquidus MAE 3.95 K, bias −2.81 K and 37/45 phase matches, with the reported 5 °C/min heating ramp. |
| Freeman Fig. 1, loaded PZ | Lean-side MAE improves from 6.05 to 5.02 K at 8 mol/kg water and from 6.24 to 4.88 K at 10 mol/kg water. The 10 mol/kg hexahydrate curve descends across the sampled loadings. The highest-loading lean markers remain 13.44 and 13.22 K too warm. Four rich limits remain in the source ledger without a declared rich solid law. |
| PZ duty stock, constrained liquid at 40 °C and 100 kPa | All four declared solids undersaturated at the rich loading and the three cooled lean loadings. Largest index log₁₀(Q/K) = −0.223 (ice, rich), with the closest hexahydrate approach −0.483 (lean from 130 °C). |
| CESAR1 C4-heat loaded at 100 kPa | Hexahydrate onset falls from 294.45 K unloaded to 270.43 K at 0.35 mol CO₂/mol amine, the last sampled loading with a crossing in 263–333 K. Four-solid checks miss Morlando's rich-side precipitation above about 0.60. |
| MDEA + PZ, 45/5 and 35/15 at 100 kPa | M0 highest unloaded/loaded crossings 29.33/21.06 °C and 36.07/34.21 °C, respectively. At 40 °C and 0.25 loading, the 45/5 hexahydrate index is −3.65 for M0 and −3.10 for M2. At 20 °C unloaded, the 45/5 indices are +0.612 and −0.681. |

The cold boundary calculations use constrained single liquids and extrapolated aqueous reaction laws where the retained temperature ranges end. [PZ solid laws and liquidus ledgers](../pz-round4-benchmark-sle/README.md#unloaded-sle) · [CESAR1 solid boundaries](../cesar1-round4/README.md) · [MDEA + PZ solid margins](../mdeapz-round4/README.md#crystallization-margin)

## Reproduction and scope

The assembler checks byte hashes against the reviewed source revisions, follows their source receipts, reads the retained PZ duty, signs four additions containing model parameters, pressure metrics, TPD counts and duty totals, and merges them with the existing W4 assembler. The full endpoint, reaction, uncertainty, solid-law and source-role records remain in the hashed source files. The staged work covers [Paper 2 #454](https://github.com/tannerpolley/Amine-Thermodynamics/issues/454). [Sour gas #453](https://github.com/tannerpolley/Amine-Thermodynamics/issues/453) stays paused. [Curation and placement ledger](../../../docs/scientific/research/paper2-curation.md)

```sh
study=analyses/paper2/unified-packet
replay=$(mktemp -d)
PYTHONPATH=.:src uv run --no-sync python "$study/assemble_paper2.py" --output "$replay"
for file in "$replay"/*; do
  cmp "$file" "$study/${file##*/}" || exit 1
done
```

To replay the PZ duty calculation with the locked Engine, add `--recompute-pz-duty` and use a scratch output directory. The assembler checks the recomputed files against the retained SHA-256 digests.
