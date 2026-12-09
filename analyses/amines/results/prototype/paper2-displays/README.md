# Paper 2 Publication-Ready Displays

Deterministic, hash-verified publication figures (vector PDF + 300-DPI PNG) and LaTeX/Markdown tables generated solely from the Astra-approved unified Paper 2 packet (`paper2-unified-packet`) and retained upstream ledgers with zero EOS recomputation and zero hard-coded numbers.

## Figures

| File | Summary | PDF (KiB) | PNG (KiB) |
|---|---|---:|---:|
| `fig1_pz_heldout_vle.{pdf,png}` | Stage 1 PZ Round 4 pressure parity and calibration vs. held-out campaign AARD against A12, zero-descent anchor, and Yi (2024) eNRTL | 50.3 | 385.9 |
| `fig2_pz_solids_and_freeman_sle.{pdf,png}` | Unloaded PZ–H₂O 4-solid phase diagram (Fosbøl T1 + held-out Hilliard DSC, invariants E1/peak/E2/P1) and loaded 8 m & 10 m Freeman Fig. 1 SLE | 44.5 | 348.8 |
| `fig3_cesar1_vle_heat_sle.{pdf,png}` | CESAR1 C4-heat vs. C0 vs. prior A12 C5-dicarb VLE/calorimetry benchmarks, unloaded Fosbøl T3 parity, and loaded hexahydrate boundary | 44.5 | 341.7 |
| `fig4_mdeapz_transfer_and_sle.{pdf,png}` | MDEA+PZ held-out Derks & Kamps/Bishnoi parity/AARD (M0 vs. M2 vs. prior A12 M0) and 45/5 vs. 35/15 crystallization saturation-index maps | 58.6 | 458.5 |
| `fig5_nonpz_blends_and_tpd_map.{pdf,png}` | Non-PZ blend VLE parity/AARD (MEA+MDEA, DEA+MDEA, MEA+AMP) and full 8-temperature TPD stability domain map showing clearing at 403.15 K | 55.0 | 471.9 |
| `fig6_unified_11solvent_duties.{pdf,png}` | Master unified 11-solvent 120 °C duty breakdown and 110–130 °C trajectories with TPD status badges and 130 °C reaction-extrapolation window | 42.8 | 497.0 |

## Tables

- `tables/tab1_pz_and_blend_parameters.tex` — Fitted parameters, bounds, and conditional SEs (PZ Round 4, 4-solid laws, CESAR1 C4-heat, MDEA+PZ M2, MEA+MDEA 3-pair) with December Kamps-stock cut lineage.
- `tables/tab2_vle_calorimetry_benchmarks.tex` — Master calibration vs. strictly held-out VLE and calorimetry benchmarks.
- `tables/tab3_sle_summary.tex` — Complete 4-solid SLE summary across Fosbøl T1–T3, Hilliard App. I.1, Freeman Fig. 1, 5 m PZ duty stock, CESAR1, and MDEA+PZ.
- `tables/tab4_unified_11solvent_duties.tex` — Master 11-solvent 110 / 120 / 130 °C stripper duty table and comparison arms.
- `tables/paper2_tables.md` — Combined Markdown edition of Tables 1–4.

## Deterministic Replay

```bash
uv run --no-sync python analyses/amines/results/prototype/paper2-displays/generate_displays.py
```
