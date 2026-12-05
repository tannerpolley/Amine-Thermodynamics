# Paper 2 Curation Ledger — Amine Blends, Solid–Liquid Boundaries, Sour Gas, and Stripper Benchmarks

**Status:** Living curation ledger (updated 2026-12-04 after all seven prototype tracks `#458`–`#464` passed independent `pse:review` and merged to `main`; strictly outside Paper 1 manuscript and dissertation sources).  
**Scope (owner direction):** Curate **aqueous amine blends + stoichiometric solid–liquid equilibria (SLE)** (`CESAR1 / AMP+PZ`, `MDEA+PZ`, `MEA+MDEA`, `DEA+MDEA`, `MEA+AMP`), **sour gas (H₂S + CO₂ + CH₄, #453)**, and **cross-amine high-temperature stripper benchmarks**, with explicit placement tags so single-amine stripper readiness (`MEA`, `DEA`, `MDEA`, `AMP`) can move cleanly into **Paper 1 / Dissertation** if it fits better there than in Paper 2.

**Authoritative Engine base:** `epcsaft==0.1.2`, commit `38fba6d496b64f932c3235359f86fc4ffa7393cf` (wheel SHA-256 `9a87674e…`). Reported Paper 1 parameters (`analyses/amines/results/move/*/reported/`) remain frozen and unchanged. Across all seven studies, **zero generic upstream `epcsaft` Engine defects or hardcoded temperature caps appeared**—every extended caloric, reaction, salting-out, and multi-pair cross-ion declaration ran natively on the locked wheel.

---

## 1. Candidate Story & Placement Map

| Evidence block | Track / directory | Status | Placement tag | Key quantitative headline |
|---|---|---|---|---|
| **Piperazine + 4 stoichiometric solids (SLE)** | `#454` · `pz-stage0`, `pz-fosbol-sle` | Reviewed & merged | **Paper 2 core** | Ice, PZ·6H₂O, PZ·½H₂O, anhydrous PZ on fixed Paper 1 base; 1.35 K hexahydrate MAE on Fosbøl Table 1; novel differentiator over Yi (2024) e-NRTL (which omits solids) |
| **CESAR1 (AMP+PZ) baseline vs. e-NRTL + SLE** | `#458` · `cesar1-epcsaft-vs-enrtl` | Reviewed, merged, closed | **Paper 2 core** | 9 primary sources curated; **9.1–10.2%** heat AARD (matches Morlando 10.2%), **2.32 K** unloaded SLE MAE (C1), **131–133%** loaded $p_{\text{CO}_2}$ AARD under tight ±0.15 two-param bounds (vs. 11.5–20.1% fitted e-NRTL) |
| **CESAR1 standard-bounded cross-ion & $1/T$ refits (`C3` / `C4`)** | `#462` · `cesar1-mdeapz-blend-refit` | Reviewed, merged, closed | **Paper 2 core** | Pivoted QR identifies `AMP–PZ`, `AMPH⁺–HPZCOO`, `AMP–PZCOO⁻`, `AMP–HPZCOO`; slashes Hartono $p_{\text{CO}_2}$ **131% → 32.0%**, held-out Brúder **123% → 44.6%**, held-out Morlando total P **15.2%**, improves Fosbøl SLE to **1.80 K MAE**, and **eliminates the 80 °C dense descent (156/156 trials clean)**; trade-off: Hartono heat rises 10.1% → 21.1–23.5% |
| **Binary blends & cross-ion transfer (`MEA+MDEA`, `DEA+MDEA`, `MDEA+PZ`, `MEA+AMP`)** | `#461`, `#463` · `amine-suite-stripper-blends`, `epcsaft-salting-out-co2-ion` | Reviewed, merged, closed | **Paper 2 core** | Zero-fit `DEA+MDEA` hits **18.0%** Austgen AARD & **2.59 GJ/t** (120 °C, clean TPD); `MEA+MDEA` drops **129.3% → 76.5% (transfer) → 49.7% (1-pair) → 24.1% (3-pair)** (**16.7%** held-out 80 °C) and clears 110 °C rich-top TPD (4 Austgen states retain dense descents); `MDEA+PZ` Kamps **44.2%** zero-fit / **40.0%** 1-pair |
| **Sour gas (H₂S + CO₂ + CH₄ in MDEA/MEA/DEA)** | `#453` · `sour-gas-stage0..3` | Reviewed & merged (paused) | **Paper 2 core** (or separate short note) | Zero-fit `B3` sulfide base: MDEA total-P ARD **51.5%** (S1 1-param: **31.3%** Kuranov/Kamps, **60.7%** Jou holdout); mixed CO₂+H₂S Dicko/Jou/Addicks benchmarked; MEA/DEA zero-fit H₂S **75.6% / 85.2%** (all low) |
| **Physical CO₂ salting-out (`CO₂–amine` & repulsive `CO₂–ion`)** | `#463` · `epcsaft-salting-out-co2-ion`, `low-hanging-checks` | Reviewed, merged, closed | **Shared / bridge** (Paper 1 revision or Paper 2 mechanism) | Slashes Wong physical Henry AARD **69.8% → 6.4%** (`PAS′-SO`) and N₂O Henry **29.8% → 7.4%**, flips cell-path secants positive, lowers MEA stripper AARD to **19.3%** & all-VLE to **29.8%**, improves `MEAH⁺Cl⁻` guardrail **8.5% → 6.2%** (126/126 zero-descent TPD); worsens Dugas 0.496 deficits & leaves 6 high-loading Jou states unresolved |
| **Complete 9-solvent high-T caloric & 423 K reaction-window unlock** | `#464` · `epcsaft-high-t-caloric-reaction-unlock` | Reviewed, merged, closed | **Shared / bridge** | 500 K water ideal-gas $C_p$ (closure `3.64e-11 J/mol`, +0.70–1.52% vs. IAPWS latent heat), PZ & AMP Joback $C_p$, 423.15 K reaction windows → **27/27 complete duties (9 solvents × 110/120/130 °C)** + **70/70 refused high-T rows** (Morlando 140–150 °C **8.4% total P**, Merkley 422 K **3.7–8.6%**, Li 140–160 °C **40.8%**) |
| **MEA rich-loading & stripper readiness (`P0` vs. `PAS` vs. `PAS′`)** | `#450` · `mea-stripper-readiness`, `mea-stripper-gates` | Reviewed, merged, closed; handed off to `MEA-Absorption-Column#120` | **Paper 1 / Dissertation candidate** (and column paper) | All-VLE (369 rows): P0 **34.7%** (−18.2% bias) → PAS′ **31.2%** (+4.0% bias); 373–393 K stripper **32.8% → 18.2%**; 360/360 bubble & 3,327 phase screens clean through 393.15 K; standalone MEA only (breaks unrefitted DEA/AMP) |
| **DEA high-T VLE, Arcis calorimetry & stripper check** | `#459` · `dea-stripper-extension` | Reviewed, merged, closed | **Paper 1 / Dissertation candidate** | 156 Kennard–Meisen (100–205 °C) + 277 Arcis rows; **525/525** phase screens through 403 K with **zero descents**; Fit A retains best Lawson 394 K holdout (**8.7%** vs. 26.3% D1) |
| **AMP calorimetry, ideal-gas $C_p$, ice SLE & e-NRTL check** | `#460` · `amp-stripper-extension` | Reviewed, merged, closed | **Paper 1 / Dissertation candidate** (also feeds Paper 2 CESAR1) | Fit A + Joback ideal-gas $C_p$ unlocks complete 30 wt% AMP duty (**2.48 GJ/t**); **beats all three e-NRTL models on Hartono 2020 total P (10.9% vs. 12.9–16.1%)**, **0.89 K** Fosbøl ice MAE, **0/18** phase descents (beats A1 on Morlando heat 17.0% vs. 31.0%) |
| **MDEA high-T audit & 403 K envelope** | `#461` · `amine-suite-stripper-blends` | Reviewed, merged, closed | **Paper 1 / Dissertation candidate** | **770/770** MDEA grid closes through 403.15 K, **45/45** TPD clean; Kuranov 413 K **4.7%** AARD, Merkley 389 K heat **0.4–7.6%** AARD (422 K: **3.7–8.6%**) |

---

## 2. Complete 9-Solvent Absorber-to-Stripper Duty Table (`#464`, 27/27 Resolved)

40 °C absorber (5 kPa CO₂) → 110 / 120 / 130 °C stripper (10 kPa CO₂), 10 K cross-exchanger approach, unloaded mass basis:

| Solvent (unloaded wt%) | Swing 120 / 130 °C (mol/kg) | 120 °C des / vap / sens (GJ/t) | Total 110 / 120 / 130 °C (GJ/t) | TPD status |
|---|---:|---:|---:|---|
| **CESAR1** (26.6 AMP / 12.8 PZ) | 2.094 / 2.214 | 1.736 / 0.240 / 0.482 | **2.53 / 2.46 / 2.38** | Clean on screen (`C3`/`C4` also 0/156 descents) |
| **AMP** (30) | 1.464 / 1.531 | 1.578 / 0.269 / 0.632 | **2.57 / 2.48 / 2.40** | Clean (0/18 Fit A) |
| **DEA + MDEA** (15 / 35) | 1.082 / 1.131 | 1.585 / 0.250 / 0.751 | **2.69 / 2.59 / 2.49** | Clean |
| **MEA PAS′** (30) | 1.605 / 1.837 | 1.865 / 0.253 / 0.538 | **2.79 / 2.66 / 2.56** | Clean |
| **MEA P0** (30) | 1.557 / 1.806 | 1.824 / 0.301 / 0.551 | **2.82 / 2.68 / 2.57** | Clean |
| **DEA** (30) | 0.995 / 1.049 | 1.608 / 0.268 / 0.923 | **2.91 / 2.80 / 2.71** | Clean (0/175) |
| **MDEA** (50) | 0.743 / 0.762 | 1.468 / 0.303 / 1.066 | **2.96 / 2.84 / 2.70** | Clean (0/45) |
| **MDEA + PZ** (45 / 5) | 0.855 / 0.894 | 1.602 / 0.316 / 0.985 | **3.04 / 2.90 / 2.76** | Clean on screen (40 °C rich blend TPD descents noted in `#461`) |
| **MEA + MDEA** (15 / 35) | 2.245 / 2.391 | 1.257 / 0.072 / 0.374 | **2.43† / 1.70 / 1.65** | †110 °C rich-top dense descent on transfer arm (cleared by 3-pair fit in `#463`, 4 Austgen states retain descents) |

---

## 3. Remaining Scientific Questions (if pushing Paper 2 further before drafting)
1. **Joint heat + pressure CESAR1 fit (`C4-heat`):** `#462` C3/C4 fitted pressures only (slashing Hartono 131% → 32% and Brúder 123% → 45% with zero TPD descents and 1.80 K SLE, while Hartono heat rose 10% → 21–23.5%). Adding Hartono's 44 heats into the C4 objective (and optionally releasing fifth-ranked `AMP–PZ(COO)₂²⁻`, QR pivot 1.53) is the clearest single remaining CESAR1 experiment.
2. **Multi-pair `MDEA+PZ` refit:** `#462` focused on CESAR1; testing the analogous `MDEAH⁺–HPZCOO` / `MDEA–PZCOO⁻` / `MDEA–HPZCOO` zwitterion-inclusive multi-pair refit on `MDEA+PZ` (holding out Derks/Bishnoi) would test whether the same zwitterion mechanism resolves `MDEA+PZ`'s 44–78% gap.
3. **Paper 1 / Dissertation vs. Paper 2 boundary:** All four single-amine stripper readiness packages (`#450`, `#459`, `#460`, MDEA `#461`) plus `#464` are ready if you want a stripper-envelope appendix or subsection in Paper 1 / the dissertation, while `#454`, `#458`, `#461`, `#462`, `#463`, and `#453` form the Paper 2 blend + SLE + sour-gas package.

---

## 4. Complete Figure Inventory (All Verified on `main`)
- CESAR1 baseline (`#458`): `analyses/amines/results/prototype/cesar1-epcsaft-vs-enrtl/figures/fig{1,2,3}_*.{png,pdf}`
- CESAR1 standard-bounded cross-ion & $1/T$ refits (`#462`): `analyses/amines/results/prototype/cesar1-mdeapz-blend-refit/figures/fig{1,2}_*.{png,pdf}`
- DEA high-T VLE & Arcis calorimetry (`#459`): `analyses/amines/results/prototype/dea-stripper-extension/figures/fig{1,2,3}_*.{png,pdf}`
- AMP calorimetry, ideal-gas $C_p$ & ice SLE (`#460`): `analyses/amines/results/prototype/amp-stripper-extension/figures/fig{1,2}_*.{png,pdf}`
- MDEA+PZ & binary blends (`#461`): `analyses/amines/results/prototype/amine-suite-stripper-blends/figures/fig{1,2}_*.{png,pdf}`
- Physical CO₂ salting-out & 3-pair `MEA+MDEA` (`#463`): `analyses/amines/results/prototype/epcsaft-salting-out-co2-ion/figures/fig{1,2}_*.{png,pdf}`
- Complete 9-solvent 110–130 °C duties & 140–150 °C unlock (`#464`): `analyses/amines/results/prototype/epcsaft-high-t-caloric-reaction-unlock/figures/fig{1,2}_*.{png,pdf}`
- MEA stripper tradeoff (`#450`): `analyses/amines/results/prototype/mea-stripper-readiness/figures/fig{1,2,3}_*.{png,pdf}`
