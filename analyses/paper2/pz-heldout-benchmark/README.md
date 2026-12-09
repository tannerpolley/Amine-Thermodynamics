# PZ pressure and loaded liquidus benchmark

Frozen A12 scores 451 of 452 source rows across six pressure datasets. Xu and Rochelle report two pressure quantities per row, giving 610 scored pressure entries in each A12 run. Changing only vapor support to keep the zwitterion HPZCOO in the liquid changes any scored prediction by at most 1.8 × 10⁻⁶ Pa. A12 is about 18 K (8 m) and 20 K (10 m) too warm at the last lean transition markers in Freeman Fig. 1.

## Source tables and comparison basis

The [source receipts](source_receipts.json) record Zotero parent and attachment keys, PDF and CSV SHA-256 digests, page and table locators, and units. The six VLE tables were recovered from retired Stage 1 records and checked against the indicated Zotero PDFs. The evaluator checks each CSV digest and row count before use. The source PDFs are needed only to verify or re-digitize the inputs.

| Source | Zotero attachment | Source rows | Basis |
| --- | --- | ---: | --- |
| [Ermatchkov et al. (2006), Tables 1–3](ermatchkov2006.csv) | R3UZX4UN | 52 | PZ and CO₂ mol/kg water, CO₂ partial pressure in kPa |
| [Derks et al. (2005), Tables 8–9](derks_2005.csv) | MTKZ5MEF | 58 | Nominal mol PZ/L solution, mol CO₂/mol PZ, CO₂ partial pressure in kPa |
| [Xu and Rochelle (2011), Table 1](xu_2011.csv) | HSYX9FUA | 159 | Mol PZ/kg water, mol CO₂/mol alkalinity, total and derived CO₂ partial pressure in kPa |
| [Kamps et al. (2003), Table 3](kamps2003-table3.csv) | VSVC3FEB | 95 | PZ and CO₂ mol/kg water, total bubble pressure in MPa |
| [Hartono et al. (2021), Tables 4–5](hartono_2021_pz.csv) | L5BIJ5I8 | 28 + 14 | PZ mass percent of unloaded solvent, mol CO₂/mol PZ, CO₂ partial and total pressure in kPa |
| [Hilliard (2008), Appendix D.2](hilliard-d2.csv) | LB7LUETY | 46 | Unloaded stock in mol PZ/kg water, PZ and water partial pressures in kPa |
| [Freeman et al. (2010), Fig. 1](freeman_fig1.csv) | EXYPAS6E | 16 lean + 4 rich | 8 and 10 mol PZ/kg water, mol CO₂/mol alkalinity, temperature in °C |

One mole of PZ supplies two moles of alkalinity. The evaluator doubles the reported Xu and Freeman alkalinity-based ratios when placing CO₂ in the feed. It converts Derks's nominal molarity to molality assuming 1.00 kg/L for the unloaded stock, as in the retired Stage 1 evaluator. Hartono Tables 4 and 5 specify 12.9 mass % PZ in the unloaded solvent. The evaluator uses this mass fraction directly.

The Kamps table retains all 95 original pressures and uses recalibrated temperatures from Ermatchkov (2006) Appendix Table 6. The ledger identifies the observed precipitation in source row 8 and excludes it from the vapor–liquid score. The two unloaded Kamps rows are eligible. Xu Table 1 retains repeated printed rows and reports total pressure corrected for the nitrogen blanket. Its CO₂ partial pressures are derived by subtracting modeled water and amine partial pressures (Eq. 1). Hilliard D.2 retains both values below 1 Pa and flags ten zero-loading samples from the D.5 campaign used to calibrate A12. Those ten PZ partial pressures are separate observations from the fitted D.5 CO₂ pressures, with shared campaign provenance. The Hilliard water measurements stay in the source CSV.

## A12 pressure results

| Source and pressure quantity | Scored / unavailable, each A12 | Historical AARD / bias (%) / RMSE (Pa) | Liquid-only AARD / bias (%) / RMSE (Pa) | Yi (2024) AARD (%) |
| --- | ---: | ---: | ---: | ---: |
| Ermatchkov, CO₂ partial | 52 / 0 | 21.94 / +7.82 / 9,232 | 21.94 / +7.82 / 9,232 | 7.8 |
| Derks, CO₂ partial | 58 / 0 | 30.28 / +18.44 / 7,714 | 30.28 / +18.44 / 7,714 | 27.9 |
| Xu and Rochelle, total | 159 / 0 | 37.40 / +17.24 / 699,941 | 37.40 / +17.24 / 699,941 | — |
| Xu and Rochelle, derived CO₂ partial | 159 / 0 | 70.27 / +44.31 / 670,290 | 70.27 / +44.31 / 670,290 | 22.3 |
| Kamps, total | 94 / 1 | 42.52 / −40.26 / 2,802,665 | 42.52 / −40.26 / 2,802,665 | Rejected (92 rows listed) |
| Hartono, CO₂ partial | 28 / 0 | 10.17 / +0.36 / 784 | 10.17 / +0.36 / 784 | 7.8 |
| Hartono, total | 14 / 0 | 33.32 / +33.32 / 202,483 | 33.32 / +33.32 / 202,483 | 20.4 |
| Hilliard D.2, PZ partial | 46 / 0 | 78.32 / −78.32 / 4.22 | 78.32 / −78.32 / 4.22 | — |

AARD is the mean absolute relative error, bias the mean signed relative error, and RMSE the root mean square pressure error. Errors use calculated minus source pressure. The matched Yi entries are eNRTL correlations on the listed campaigns. The A12 entries are comparison calculations outside the A12 fit objective. Yi Table 3 gives 18.0% for Hilliard **D.5 loaded CO₂**, a different observable and dataset from the D.2 PZ volatility scored here. The [historical](vle_a12-historical.csv) and [liquid-only](vle_a12-liquid-only.csv) files retain per-row predictions, solver evidence, reaction-law extrapolation flags, and source exclusions. [Yi et al. (2024), Table 3](https://doi.org/10.1016/j.seppur.2024.127924)

Pressure predictions are local native reactive bubble-point states evaluated at the observed liquid composition. At zero CO₂, the fluid supports reduce to the unloaded PZ–water system with water dissociation and PZ protonation in the liquid. The two A12 runs use the same archived component, pair, and reaction parameters. The historical support permits HPZCOO in the vapor and the liquid-only support permits H₂O, CO₂, and PZ there. Scores require a successful Engine solve, requested row tolerance, a normalized vapor phase, and a finite positive pressure. The largest scored native row residual was 9.4 × 10⁻¹³. The calculation evaluates unchanged reaction coefficients at the requested temperature, including beyond declared intervals. The hot Xu campaign probes extrapolation. A12's documented liquid stability misses also limit the interpretation of these local equilibrium comparisons. [Stage 0 replay and stability probe](../../amines/results/prototype/pz-stage0/README.md)

## Freeman loaded liquidus

![Loaded liquidus curves for frozen A12 at 8 and 10 m](loaded_sle.png)

| Mol PZ/kg water | Lean points scored | MAE (K) | Signed bias (K) | RMSE (K) |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 8 / 8 | 6.05 | +5.10 | 9.10 |
| 10 | 8 / 8 | 6.24 | +5.08 | 9.45 |

A12 uses the [retained Fosbøl solid laws](../../amines/results/prototype/pz-fosbol-sle/README.md) for ice, PZ·6H₂O, PZ·½H₂O and anhydrous PZ, evaluated with the historical A12 liquid parameters at 100 kPa for both vapor variants. The calculation keeps all analytical CO₂ in the reacting liquid. The retained laws came from the earlier unloaded SLE benchmark using the Paper 1 shared liquid base and A12 PZ parameters. In this test all solid-law coefficients stay fixed. The same calculation applies to a candidate liquid endpoint. Loaded and subfreezing curves extrapolate the laws. The lean score solves the assigned hexahydrate exactly at each digitized loading using the existing saturation solver. It is independent of grid interpolation. The plotted envelope solves the maximum saturation residual over the four declared solids.

The [Freeman transcription](freeman_fig1.csv) retains centers in the PDF's original embedded Fig. 1 raster (496 × 358 px), with linear calibration at 0 and 0.5 mol CO₂/mol alkalinity and 0 and 50 °C. The [QA overlay](qa_freeman_fig1_overlay.png) shows center alignment and the calibration endpoints. The two series share one visible zero-loading marker, represented once per series. A second pair near 0.1 overlaps in the raster. A one-pixel pick corresponds to roughly 0.0012 mol/mol and 0.18 K. The four rich-side markers identify tested solutions that stayed liquid. They delimit the side labeled H⁺PZCOO⁻·H₂O in Fig. 1. The [point ledger](freeman_sle_results.csv) preserves those limits with the solid law marked undeclared. [Freeman et al. (2010), §§2.2 and 3.1, Fig. 1](https://doi.org/10.1016/j.ijggc.2009.10.008)

The [grid ledger](loaded_sle_curves.csv) retains all 240 combinations of loading, molality and solid or envelope. In 135 cases the saturation residuals have the same sign at 232 K and 395 K. The grid therefore has no bracketed root for those solid conditions. At 8 m and 0.28 loading, the isolated hexahydrate calculation stalled at a temperature within 3 × 10⁻⁹ K of the envelope's hexahydrate root. At 10 m and 0.30, the envelope's liquid trial stalled while the separately solved hexahydrate root governed the envelope. At the recovered roots the hexahydrate log saturation residual is within 1.4 × 10⁻⁹ and the nearest competing solid is undersaturated by at least 0.62 in log saturation. The ledger preserves the initial failure diagnostics and equivalent roots.

## Replay

Run from the repository root with the locked Engine wheel installed. The evaluator needs the retained Stage 0 endpoint archive and Fosbøl solid laws in the adjacent prototype directories. All calculations use the existing Engine and prototype methods.

```bash
OMP_NUM_THREADS=1 AGENT_HEAVY_CORES=3 agent-heavy uv run --no-sync python \
  analyses/paper2/pz-heldout-benchmark/evaluate.py
```

Wave 2 uses the liquid-only vapor declaration with the candidate endpoint:

```bash
OMP_NUM_THREADS=1 AGENT_HEAVY_CORES=3 agent-heavy uv run --no-sync python \
  analyses/paper2/pz-heldout-benchmark/evaluate.py \
  --params path/to/new_pz.json --output path/to/stage1-benchmark
```

The input can be a PZ endpoint containing `parameters` and `reactions`, or a fit report with that object under `endpoint` (JSON or gzipped JSON). A standalone Engine parameter mapping uses the historical A12 aqueous reactions. For a refit with changed reaction coefficients, provide the full endpoint. The evaluator expects the archived single-PZ species and reaction declaration. Candidate outputs default to `./pz-heldout-candidate` and the A12 run writes into this folder. The [summary](summary.json) records source, model and wheel checksums and comparison metrics. Pass `--variant liquid-only --output /path/to/replay` to rerun only the corrected A12 declaration.
