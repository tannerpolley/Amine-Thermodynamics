# Paper 2 Curation Ledger — Amine Blends, Solid–Liquid Boundaries, Sour Gas, and Stripper Benchmarks

**Status:** Living curation ledger (updated 2026-12-04 after all **nine** prototype tracks `#458`–`#466` passed independent `pse:review` and merged to `main`; strictly outside Paper 1 manuscript and dissertation sources).  
**Scope (owner direction):** Curate **aqueous amine blends + stoichiometric solid–liquid equilibria (SLE)** (`CESAR1 / AMP+PZ`, `MDEA+PZ`, `MEA+MDEA`, `DEA+MDEA`, `MEA+AMP`), **sour gas (H₂S + CO₂ + CH₄, #453)**, and **cross-amine high-temperature stripper benchmarks**, with explicit placement tags so single-amine stripper readiness (`MEA`, `DEA`, `MDEA`, `AMP`) can move cleanly into **Paper 1 / Dissertation** if it fits better there than in Paper 2.

**Authoritative Engine base:** `epcsaft==0.1.2`, commit `38fba6d496b64f932c3235359f86fc4ffa7393cf` (wheel SHA-256 `9a87674e…`). Reported Paper 1 parameters (`analyses/amines/results/move/*/reported/`) remain frozen and unchanged. Across all nine studies, **zero generic upstream `epcsaft` Engine defects or hardcoded temperature caps appeared**—every extended caloric, reaction, salting-out, and multi-pair cross-ion/zwitterion declaration ran natively on the locked wheel.

---

## 1. Candidate Story & Placement Map

| Evidence block | Track / directory | Status | Placement tag | Key quantitative headline |
|---|---|---|---|---|
| **Piperazine + 4 stoichiometric solids (SLE)** | `#454` · `pz-stage0`, `pz-fosbol-sle` | Reviewed & merged | **Paper 2 core** | Ice, PZ·6H₂O, PZ·½H₂O, anhydrous PZ on fixed Paper 1 base; 1.35 K hexahydrate MAE on Fosbøl Table 1; novel differentiator over Yi (2024) e-NRTL (which omits solids) |
| **CESAR1 (AMP+PZ) progression (`C0` → `C4` → `C5-dicarb`) vs. e-NRTL + SLE** | `#458`, `#462`, `#465` · `cesar1-epcsaft-vs-enrtl`, `cesar1-mdeapz-blend-refit`, `cesar1-joint-heat-dicarbamate` | Reviewed, merged, closed | **Paper 2 core** | 9 primary sources curated; pivoted QR identifies `AMP–PZ`, `AMPH⁺–HPZCOO`, `AMP–PZCOO⁻`, `AMP–HPZCOO`, `AMP–PZ(COO)₂²⁻`. Joint `C5-dicarb` (all 6 parameters strictly interior, slope +192.9 K) cuts Hartono $p_{\text{CO}_2}$ **133.1% → 25.04%**, held-out Brúder **125.0% → 42.13%**, held-out Morlando total P **19.69%** (C4: **15.23%**), Hartono heat **17.04%** (C0: 10.1%, C4: 23.5%), unloaded Fosbøl SLE **6.68 K → 1.60 K MAE**, **0/156 dense descents + 0/91 duty descents**, and realistic 110/120/130 °C CESAR1 duties (**3.12 / 3.00 / 2.88 GJ/t**; C4-heat **2.89 / 2.83 / 2.75 GJ/t**) |
| **MDEA + PZ zwitterion-inclusive multi-pair refit (`M0` → `M2`)** | `#461`, `#466` · `amine-suite-stripper-blends`, `mdeapz-zwitterion-blend-refit` | Reviewed, merged, closed | **Paper 2 core** | Joint Kamps (80 °C) + Bishnoi (40–70 °C) refit `M2` with **all 84 Derks rows strictly held out** slashes out-of-sample Derks $p_{\text{CO}_2}$ **77.90% → 21.71%** (matching Derks's own fitted e-EOS 16.2–27.2% purely out-of-sample!), cuts Kamps **44.17% → 27.69%** (beating Kamps Pitzer ~35%) and Bishnoi **41.09% → 20.93%**, and cuts 110/120/130 °C duties to **2.83 / 2.70 / 2.57 GJ/t** with **0/182 duty endpoint descents** (40 °C / 0.50 loading dense descent remains at −0.125 RT) |
| **Binary blends & cross-ion transfer (`MEA+MDEA`, `DEA+MDEA`, `MEA+AMP`)** | `#461`, `#463` · `amine-suite-stripper-blends`, `epcsaft-salting-out-co2-ion` | Reviewed, merged, closed | **Paper 2 core** | Zero-fit `DEA+MDEA` hits **18.0%** Austgen AARD & **2.59 GJ/t** (120 °C, clean TPD); `MEA+MDEA` drops **129.3% → 76.5% (transfer) → 49.7% (1-pair) → 24.1% (3-pair)** (**16.7%** held-out 80 °C) and clears 110 °C rich-top TPD (4 Austgen states retain dense descents) |
| **Sour gas (H₂S + CO₂ + CH₄ in MDEA/MEA/DEA)** | `#453` · `sour-gas-stage0..3` | Reviewed & merged (paused) | **Paper 2 core** (or separate short note) | Zero-fit `B3` sulfide base: MDEA total-P ARD **51.5%** (S1 1-param: **31.3%** Kuranov/Kamps, **60.7%** Jou holdout); mixed CO₂+H₂S Dicko/Jou/Addicks benchmarked; MEA/DEA zero-fit H₂S **75.6% / 85.2%** (all low) |
| **Physical CO₂ salting-out (`CO₂–amine` & repulsive `CO₂–ion`)** | `#463` · `epcsaft-salting-out-co2-ion`, `low-hanging-checks` | Reviewed, merged, closed | **Shared / bridge** (Paper 1 revision or Paper 2 mechanism) | Slashes Wong physical Henry AARD **69.8% → 6.4%** (`PAS′-SO`) and N₂O Henry **29.8% → 7.4%**, flips cell-path secants positive, lowers MEA stripper AARD to **19.3%** & all-VLE to **29.8%**, improves `MEAH⁺Cl⁻` guardrail **8.5% → 6.2%** (126/126 zero-descent TPD); worsens Dugas 0.496 deficits & leaves 6 high-loading Jou states unresolved |
| **Complete 9-solvent high-T caloric & 423 K reaction-window unlock** | `#464` · `epcsaft-high-t-caloric-reaction-unlock` | Reviewed, merged, closed | **Shared / bridge** | 500 K water ideal-gas $C_p$ (closure `3.64e-11 J/mol`, +0.70–1.52% vs. IAPWS latent heat), PZ & AMP Joback $C_p$, 423.15 K reaction windows → **27/27 complete duties (9 solvents × 110/120/130 °C)** + **70/70 refused high-T rows** (Morlando 140–150 °C **8.4% total P**, Merkley 422 K **3.7–8.6%**, Li 140–160 °C **40.8%**) |
| **MEA rich-loading & stripper readiness (`P0` vs. `PAS` vs. `PAS′`)** | `#450` · `mea-stripper-readiness`, `mea-stripper-gates` | Reviewed, merged, closed; handed off to `MEA-Absorption-Column#120` | **Paper 1 / Dissertation candidate** (and column paper) | All-VLE (369 rows): P0 **34.7%** (−18.2% bias) → PAS′ **31.2%** (+4.0% bias); 373–393 K stripper **32.8% → 18.2%**; 360/360 bubble & 3,327 phase screens clean through 393.15 K; standalone MEA only (breaks unrefitted DEA/AMP) |
| **DEA high-T VLE, Arcis calorimetry & stripper check** | `#459` · `dea-stripper-extension` | Reviewed, merged, closed | **Paper 1 / Dissertation candidate** | 156 Kennard–Meisen (100–205 °C) + 277 Arcis rows; **525/525** phase screens through 403 K with **zero descents**; Fit A retains best Lawson 394 K holdout (**8.7%** vs. 26.3% D1) |
| **AMP calorimetry, ideal-gas $C_p$, ice SLE & e-NRTL check** | `#460` · `amp-stripper-extension` | Reviewed, merged, closed | **Paper 1 / Dissertation candidate** (also feeds Paper 2 CESAR1) | Fit A + Joback ideal-gas $C_p$ unlocks complete 30 wt% AMP duty (**2.48 GJ/t**); **beats all three e-NRTL models on Hartono 2020 total P (10.9% vs. 12.9–16.1%)**, **0.89 K** Fosbøl ice MAE, **0/18** phase descents (beats A1 on Morlando heat 17.0% vs. 31.0%) |
| **MDEA high-T audit & 403 K envelope** | `#461` · `amine-suite-stripper-blends` | Reviewed, merged, closed | **Paper 1 / Dissertation candidate** | **770/770** MDEA grid closes through 403.15 K, **45/45** TPD clean; Kuranov 413 K **4.7%** AARD, Merkley 389 K heat **0.4–7.6%** AARD (422 K: **3.7–8.6%**) |

---

## 2. Final Verified Stripper Duty Ranking Across All 9 Solvents (110 / 120 / 130 °C)

40 °C absorber (5 kPa CO₂) → 110 / 120 / 130 °C stripper (10 kPa CO₂), 10 K cross-exchanger approach, unloaded mass basis (combining `#464` single-amine/baseline rows with updated refitted `#465` CESAR1 and `#466` MDEA+PZ rows):

| Solvent (unloaded wt%) | Arm / source | Total 110 / 120 / 130 °C (GJ/t CO₂) | TPD status |
|---|---|---:|---|
| **AMP** (30) | Fit A (`#460`, `#464`) | **2.57 / 2.48 / 2.40** | Clean (0/18 Fit A) |
| **DEA + MDEA** (15 / 35) | Zero/transfer (`#461`, `#464`) | **2.69 / 2.59 / 2.49** | Clean |
| **MEA PAS′** (30) | `#450` / `#464` | **2.79 / 2.66 / 2.56** | Clean |
| **MEA P0** (30) | Fit A (`#464`) | **2.82 / 2.68 / 2.57** | Clean |
| **MDEA + PZ** (45 / 5) | `M2` (`#466`) vs. `M0` (`#464`) | **2.83 / 2.70 / 2.57** (M0: 3.04 / 2.90 / 2.76) | Clean on duty endpoints (0/182); 40 °C / 0.50 loading dense descent remains |
| **DEA** (30) | Fit A (`#459`, `#464`) | **2.91 / 2.80 / 2.71** | Clean (0/175) |
| **MDEA** (50) | Fit A (`#461`, `#464`) | **2.96 / 2.84 / 2.70** | Clean (0/45) |
| **CESAR1** (26.6 AMP / 12.8 PZ) | `C4-heat` / `C5-dicarb` (`#465`) vs. `C2a` (`#464`) | **2.89 / 2.83 / 2.75** (`C4-heat`) · **3.12 / 3.00 / 2.88** (`C5-dicarb`) · (C2a: 2.53 / 2.46 / 2.38) | Clean (0/156 grid + 0/91 duty endpoints) |
| **MEA + MDEA** (15 / 35) | Transfer (`#464`) | **2.43† / 1.70 / 1.65** | †110 °C rich-top dense descent on transfer arm (cleared by 3-pair fit in `#463`; 4 Austgen states retain descents) |

---

## 3. Complete Figure Inventory (All Independently Reviewed & Verified on `main`)
- CESAR1 baseline (`#458`): `analyses/amines/results/prototype/cesar1-epcsaft-vs-enrtl/figures/fig{1,2,3}_*.{png,pdf}`
- CESAR1 standard-bounded cross-ion & $1/T$ refits (`#462`): `analyses/amines/results/prototype/cesar1-mdeapz-blend-refit/figures/fig{1,2}_*.{png,pdf}`
- CESAR1 joint heat + 5th-ranked dicarbamate (`#465`): `analyses/amines/results/prototype/cesar1-joint-heat-dicarbamate/figures/fig{1,2}_*.{png,pdf}`
- MDEA+PZ zwitterion multi-pair refit (`#466`): `analyses/amines/results/prototype/mdeapz-zwitterion-blend-refit/figures/fig{1,2}_*.{png,pdf}`
- DEA high-T VLE & Arcis calorimetry (`#459`): `analyses/amines/results/prototype/dea-stripper-extension/figures/fig{1,2,3}_*.{png,pdf}`
- AMP calorimetry, ideal-gas $C_p$ & ice SLE (`#460`): `analyses/amines/results/prototype/amp-stripper-extension/figures/fig{1,2}_*.{png,pdf}`
- MDEA+PZ baseline & binary blends (`#461`): `analyses/amines/results/prototype/amine-suite-stripper-blends/figures/fig{1,2}_*.{png,pdf}`
- Physical CO₂ salting-out & 3-pair `MEA+MDEA` (`#463`): `analyses/amines/results/prototype/epcsaft-salting-out-co2-ion/figures/fig{1,2}_*.{png,pdf}`
- Complete 9-solvent 110–130 °C duties & 140–150 °C unlock (`#464`): `analyses/amines/results/prototype/epcsaft-high-t-caloric-reaction-unlock/figures/fig{1,2}_*.{png,pdf}`
- MEA stripper tradeoff (`#450`): `analyses/amines/results/prototype/mea-stripper-readiness/figures/fig{1,2,3}_*.{png,pdf}`
