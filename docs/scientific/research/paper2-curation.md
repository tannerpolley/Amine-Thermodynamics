# Paper 2 Curation Ledger — Amine Blends, Solid–Liquid Boundaries, Sour Gas, and Stripper Benchmarks

**Status:** Living curation ledger (updated 2026-12-04; strictly outside Paper 1 manuscript and dissertation sources).  
**Scope (owner direction):** Curate **aqueous amine blends + stoichiometric solid–liquid equilibria (SLE)** (`CESAR1 / AMP+PZ`, `MDEA+PZ`, `MEA+MDEA`, `DEA+MDEA`, `MEA+AMP`), **sour gas (H₂S + CO₂ + CH₄, #453)**, and **cross-amine high-temperature stripper benchmarks**, with explicit placement tags so single-amine stripper readiness (`MEA`, `DEA`, `MDEA`, `AMP`) can move cleanly into **Paper 1 / Dissertation** if it fits better there than in Paper 2.

**Authoritative Engine base:** `epcsaft==0.1.2`, commit `38fba6d496b64f932c3235359f86fc4ffa7393cf` (wheel SHA-256 `9a87674e…`). Reported Paper 1 parameters (`analyses/amines/results/move/*/reported/`) remain frozen and unchanged.

---

## 1. Candidate Story & Placement Map

| Evidence block | Track / directory | Current status | Placement tag | Key quantitative headline |
|---|---|---|---|---|
| **Piperazine + 4 stoichiometric solids (SLE)** | `#454` · `pz-stage0`, `pz-fosbol-sle` | Reviewed & merged on `main` | **Paper 2 core** | Ice, PZ·6H₂O, PZ·½H₂O, anhydrous PZ on fixed Paper 1 base; 1.35 K hexahydrate MAE on Fosbøl Table 1; novel differentiator over Yi (2024) e-NRTL (which omits solids) |
| **CESAR1 (AMP+PZ) baseline vs. e-NRTL + SLE** | `#458` · `cesar1-epcsaft-vs-enrtl` | Reviewed, merged, closed | **Paper 2 core** | 9 primary sources curated; **9.1–10.2% heat AARD** (matches Morlando 10.2%), **2.32 K** unloaded SLE MAE (C1), **131–133% loaded $p_{\text{CO}_2}$ AARD** under tight ±0.15 two-param bounds (vs. 11.5–20.1% e-NRTL) |
| **CESAR1 & MDEA+PZ multi-pair cross-ion & $1/T$ tweak** | `#462` · `cesar1-mdeapz-blend-refit` | **Running** (Codex Astra) | **Paper 2 core** | Testing standard `[-1.0, +1.0]` cross-ion + $1/T$ refits with Brúder & Morlando strictly held out |
| **Binary blends & cross-ion transfer (`MEA+MDEA`, `DEA+MDEA`, `MDEA+PZ`, `MEA+AMP`)** | `#461` · `amine-suite-stripper-blends`, `low-hanging-checks` | Reviewed, merged, closed | **Paper 2 core** | Zero-fit `DEA+MDEA` hits **18.0%** Austgen AARD & **2.59 GJ/t** at 120 °C (clean TPD); zero-fit cross-ion transfer cuts `MEA+MDEA` **129.3% → 76.5%** (**49.7%** 1-param fit); `MDEA+PZ` Kamps **44.2%** zero-fit / **40.0%** 1-param fit |
| **Sour gas (H₂S + CO₂ + CH₄ in MDEA/MEA/DEA)** | `#453` · `sour-gas-stage0..3` | Reviewed & merged on `main` (paused) | **Paper 2 core** (or separate short note) | Zero-fit `B3` sulfide base: MDEA total-P ARD **51.5%** (S1 1-param: **31.3%** Kuranov/Kamps, **60.7%** Jou holdout); mixed CO₂+H₂S Dicko/Jou/Addicks benchmarked; MEA/DEA zero-fit H₂S **75.6% / 85.2%** (all low) |
| **Physical CO₂ salting-out (`CO₂–amine` & `CO₂–ion`)** | `#463` · `epcsaft-salting-out-co2-ion`, `low-hanging-checks` | **Running** (Codex Sol) | **Shared / bridge** (Paper 1 revision or Paper 2 mechanism) | Diagnoses Paper 1's −69.8% Wong physical Henry salting-in bias; testing whether repulsive `CO₂–ion` fixes Wong, rich MEA/Dugas, `MEA+MDEA`, and hot DEA |
| **MEA rich-loading & stripper readiness (`P0` vs. `PAS` vs. `PAS′`)** | `#450` · `mea-stripper-readiness`, `mea-stripper-gates` | Reviewed, merged, closed; handed off to `MEA-Absorption-Column#120` | **Paper 1 / Dissertation candidate** (and column paper) | All-VLE (369 rows): P0 **34.7%** (−18.2% bias) → PAS′ **31.2%** (+4.0% bias); 373–393 K stripper **32.8% → 18.2%**; 360/360 bubble & 3,327 phase screens clean through 393.15 K; standalone MEA only (breaks unrefitted DEA/AMP) |
| **DEA high-T VLE, Arcis calorimetry & stripper check** | `#459` · `dea-stripper-extension` | Reviewed, merged, closed | **Paper 1 / Dissertation candidate** | 156 Kennard–Meisen (100–205 °C) + 277 Arcis rows; 525/525 phase screens through 403 K with **zero descents**; Fit A retains best Lawson 394 K holdout (**8.7%** vs. 26.3% D1) |
| **AMP calorimetry, ideal-gas $C_p$, ice SLE & e-NRTL check** | `#460` · `amp-stripper-extension` | Reviewed, merged, closed | **Paper 1 / Dissertation candidate** (also feeds Paper 2 CESAR1) | Fit A + Joback ideal-gas $C_p$ unlocks complete 30 wt% AMP duty (**2.48 GJ/t**); **beats e-NRTL on Hartono 2020 total P (10.9% vs. 12.9–16.1%)**, **0.89 K** Fosbøl ice MAE, **0/18** phase descents (beats A1 on Morlando heat 17.0% vs. 31.0%) |
| **MDEA high-T audit & 403 K envelope** | `#461` · `amine-suite-stripper-blends` | Reviewed, merged, closed | **Paper 1 / Dissertation candidate** | **770/770** MDEA grid closes through 403.15 K, **45/45** TPD clean; Kuranov 413 K **4.7%** AARD, Merkley 389 K heat **0.4–7.6%** AARD |
| **High-T caloric & 303–423 K reaction-window unlock** | `#464` · `epcsaft-high-t-caloric-reaction-unlock` | **Running** (Codex Sol) | **Shared / bridge** | Extending water ideal-gas $C_p$ to 500 K, adding PZ $C_p$, extending reaction windows to 423 K (unlocking 130 °C duties across all 9 solvents + scoring refused 140–150 °C Morlando/Li and 422 K Merkley rows) |

---

## 2. Verified Quantitative Comparison Across the Full Amine & Blend Portfolio

### Single amines at absorber-to-stripper conditions (Fit A baseline unless noted)
- **MEA 30 wt%:** P0 gives 34.7% all-VLE / 32.8% stripper-band AARD, 2.68 GJ/t (120 °C), 0 phase descents through 393.15 K. Standalone `PAS′` improves stripper-band AARD to 18.2% (393 K: 20.5%), 2.66 GJ/t, 0 phase descents, at the cost of lean/333 K/original Hilliard–Jou agreement and breaking unrefitted DEA/AMP transfer.
- **DEA 30 wt%:** Fit A gives 11.8% hot fitted $p_{\text{CO}_2}$, 8.7% withheld Lawson 394.3 K, 2.80 GJ/t (120 °C) / 2.71 GJ/t (130 °C), 0/175 phase descents through 403.15 K. Decoupled D1 improves Kennard–Meisen 100–140 °C (64.3% → 29.3%) at the cost of Lawson 394 K (8.7% → 26.3%).
- **MDEA 50 wt%:** Fit A closes 770/770 states through 403.15 K (45/45 TPD clean), 4.0% Kuranov / 1.8% Kim fitted hot total P, 4.7% Kuranov 413 K holdout, 0.4–7.6% Merkley 389 K heat, 2.84 GJ/t (120 °C) / 2.70 GJ/t (130 °C).
- **AMP 30 wt%:** Fit A + Joback ideal-gas $C_p$ gives 10.9% Hartono 2020 total P (beating Hartono/Yi/Morlando e-NRTL 12.9–16.1%), 10.6% Hartono 2021 total P, 17.0% Morlando heat, 0.89 K Fosbøl ice SLE MAE, 0/18 phase descents, and **2.48 GJ/t** total duty at 120 °C (lowest of all four single amines!).

### Binary blends & CESAR1 vs. e-NRTL (current baseline; `#462`/`#463`/`#464` in flight)
- **DEA + MDEA:** Zero-fit **17.96%** Austgen (40/80 °C, 2/2 M); 15/35 wt% stripper duty **2.69 / 2.59 / 2.49 GJ/t** at 110 / 120 / 130 °C with clean TPD.
- **MEA + MDEA:** Austgen improves **129.3% (zero-fit) → 76.5% (zero-fit cross-ion transfer) → 49.7% (1-param fit)**; 110 °C rich-top TPD shows weak dense descent (`TPD/RT = −0.00426`); multi-pair + salting-out fix running in `#463`.
- **MDEA + PZ:** Kamps total P **44.2% (zero-fit) → 40.0% (1-param fit)**; Derks/Bishnoi partial P 77.9% / 41.1% zero-fit (worsened by single-pair Kamps fit); multi-pair refit running in `#462`.
- **AMP + PZ (CESAR1):** Zero-fit / unloaded-fit / ±0.15-bounded C2 give **10.1 / 9.1 / 10.2%** Hartono heat AARD, **6.68 / 2.32 / 6.60 K** unloaded Fosbøl SLE MAE, loaded PZ·6H₂O onset curve (30.9 → −30.4 °C), but **133 / 303 / 131%** Hartono partial-P AARD vs. 11.5–20.1% for fitted e-NRTL, plus one dense descent at 80 °C / 0.65 loading. Standard `[-1.0, +1.0]` multi-pair & $1/T$ refit running in `#462`.

---

## 3. Active Exploratory Gaps & Open Decisions
1. **Can standard-bounded cross-ion + $1/T$ ePC-SAFT match e-NRTL on CESAR1 & MDEA+PZ?** — Being answered in `#462`.
2. **Does physical `CO₂–amine` + repulsive `CO₂–ion` salting-out fix Wong (−69.8%), Dugas rich loading, and `MEA+MDEA`?** — Being answered in `#463`.
3. **What are complete 110–130 °C duties for all 9 solvents (including AMP, MDEA+PZ, CESAR1) and 140–150 °C CESAR1 / 422 K Merkley scores once water $C_p$, PZ $C_p$, and 423 K reaction windows are unlocked?** — Being answered in `#464`.
4. **Paper 1 / Dissertation vs. Paper 2 boundary:** Keep single-amine stripper readiness (`#450`, `#459`, `#460`, MDEA) tagged as optional Paper 1 / dissertation material until `#462`–`#464` settle the final Paper 2 blend story.

---

## 4. Figure Inventory (Ready on `main`)
- CESAR1 (`#458`): `analyses/amines/results/prototype/cesar1-epcsaft-vs-enrtl/figures/fig{1,2,3}_*.{png,pdf}`
- DEA (`#459`): `analyses/amines/results/prototype/dea-stripper-extension/figures/fig{1,2,3}_*.{png,pdf}`
- AMP (`#460`): `analyses/amines/results/prototype/amp-stripper-extension/figures/fig{1,2}_*.{png,pdf}`
- Blends & full suite (`#461`): `analyses/amines/results/prototype/amine-suite-stripper-blends/figures/fig{1,2}_*.{png,pdf}`
- MEA stripper tradeoff (`#450`): `analyses/amines/results/prototype/mea-stripper-readiness/figures/fig{1,2,3}_*.{png,pdf}`
