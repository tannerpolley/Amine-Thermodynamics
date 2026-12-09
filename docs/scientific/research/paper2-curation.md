# Paper 2 Curation Ledger — Amine Blends, Solid–Liquid Boundaries, Sour Gas, and Stripper Benchmarks

**Status:** Living curation ledger, updated 2026-12-08 after independent review of the Wave 1 and Wave 2 inputs. The unified packet assembles the selected Round 4 arms and adds a standalone PZ duty check. The December 4 prototype tracks remain the historical A12 and single-amine comparisons.

**Scope (owner direction):** Curate **aqueous amine blends + stoichiometric solid–liquid equilibria (SLE)** (`CESAR1 / AMP+PZ`, `MDEA+PZ`, `MEA+MDEA`, `DEA+MDEA`, `MEA+AMP`), **sour gas (H₂S + CO₂ + CH₄, #453)**, and **cross-amine high-temperature stripper benchmarks**, with explicit placement tags so single-amine stripper readiness (`MEA`, `DEA`, `MDEA`, `AMP`) can move cleanly into **Paper 1 / Dissertation** if it fits better there than in Paper 2.

**Authoritative Engine base:** `epcsaft==0.1.2`, commit `38fba6d496b64f932c3235359f86fc4ffa7393cf` (wheel SHA-256 `9a87674e…`). Reported Paper 1 parameters (`analyses/amines/results/move/*/reported/`) remain frozen and unchanged. Across all nine studies, **zero generic upstream `epcsaft` Engine defects or hardcoded temperature caps appeared**—every extended caloric, reaction, salting-out, and multi-pair cross-ion/zwitterion declaration ran natively on the locked wheel.

---

## 1. Candidate Story & Placement Map

| Evidence block | Track / directory | Status | Placement tag | Key quantitative headline |
|---|---|---|---|---|
| **Piperazine + four stoichiometric solids (SLE)** | [#454](https://github.com/tannerpolley/Amine-Thermodynamics/issues/454) · [Stage 1](../../../analyses/pz/README.md), [pressure and SLE](../../../analyses/amines/results/prototype/pz-round4-benchmark-sle/README.md) | Round 4 selected after review | **Paper 2 core** | 20.72% Hilliard D.5 calibration AARD, 15.61% held-out Ermatchkov and 24.29% held-out Xu–Rochelle total pressure. Five TPD descents on 3,893 states, three liquid at 313.15 K and 5.07 m. Two inherited Kamps-stock cuts, zero Kamps pressure residuals. Fosbøl Table 1 hexahydrate MAE 1.35 K. At 40 °C the four declared solids remain undersaturated on the rich and cooled lean duty states. |
| **CESAR1 AMP + PZ** | `#458`, `#462`, `#465` · [Round 4 cascade](../../../analyses/amines/results/prototype/paper2-cesar1-round4/README.md) | C4-heat selected, C5-dicarb retained for comparison | **Paper 2 core** | C4-heat gives 23.53% Hartono partial pressure and 13.99% heat AARD in calibration. Held-out Brúder 36.86%, Morlando total pressure 16.66% and heat 18.58%, Li 36.36%. Fosbøl Table 3 onset MAE 1.41 K. Zero descents in 1,637 available parents, ten Li searches unavailable at 160 °C. |
| **MDEA + PZ** | `#461`, `#466` · [Round 4 cascade](../../../analyses/amines/results/prototype/paper2-mdeapz-round4/README.md) | Zero-fit M0 selected, fitted M2 retained for comparison | **Paper 2 core** | Derks held-out AARD 17.97% on M0 versus 77.90% on A12 M0. Round 4 M2 reaches 24.52% Bishnoi correlation AARD and 51.28% on Derks. M0 gives 0/523 TPD descents, M2 gives 26/523 including zero at the duty endpoints. The 45/5 M0 highest unloaded and loaded hexahydrate crossings are 29.33 and 21.06 °C. |
| **Binary blends and cross-ion transfer** | `#461`, `#463` · [Non-PZ blends](../../../analyses/amines/results/prototype/paper2-nonpz-blends/README.md) | Reviewed, selected | **Paper 2 core** | Three-pair MEA + MDEA gives 24.15% Austgen correlation AARD and 114/301 TPD descents, including the shallow 40 °C rich-parent descent that conditions all three duties. Zero-fit DEA + MDEA gives 17.96% Austgen AARD and 0/301 descents. Zero-fit MEA + AMP gives 25.14% Choi 21/9 AARD with the 0.025 kPa point omitted and 0/943 descents across all three stocks. |
| **Sour gas (H₂S + CO₂ + CH₄ in MDEA/MEA/DEA)** | `#453` · `sour-gas-stage0..3` | Reviewed & merged (paused) | **Paper 2 core** (or separate short note) | Zero-fit `B3` sulfide base: MDEA total-P ARD **51.5%** (S1 1-param: **31.3%** Kuranov/Kamps, **60.7%** Jou holdout); mixed CO₂+H₂S Dicko/Jou/Addicks benchmarked; MEA/DEA zero-fit H₂S **75.6% / 85.2%** (all low) |
| **Physical CO₂ salting-out (`CO₂–amine` & repulsive `CO₂–ion`)** | `#463` · `epcsaft-salting-out-co2-ion`, `low-hanging-checks` | Reviewed, merged, closed | **Shared / bridge** (Paper 1 revision or Paper 2 mechanism) | Slashes Wong physical Henry AARD **69.8% → 6.4%** (`PAS′-SO`) and N₂O Henry **29.8% → 7.4%**, flips cell-path secants positive, lowers MEA stripper AARD to **19.3%** & all-VLE to **29.8%**, improves `MEAH⁺Cl⁻` guardrail **8.5% → 6.2%** (126/126 zero-descent TPD); worsens Dugas 0.496 deficits & leaves 6 high-loading Jou states unresolved |
| **Complete 9-solvent high-T caloric & 423 K reaction-window unlock** | `#464` · `epcsaft-high-t-caloric-reaction-unlock` | Reviewed, merged, closed | **Shared / bridge** | 500 K water ideal-gas $C_p$ (closure `3.64e-11 J/mol`, +0.70–1.52% vs. IAPWS latent heat), PZ & AMP Joback $C_p$, 423.15 K reaction windows → **27/27 complete duties (9 solvents × 110/120/130 °C)** + **70/70 refused high-T rows** (Morlando 140–150 °C **8.4% total P**, Merkley 422 K **3.7–8.6%**, Li 140–160 °C **40.8%**) |
| **MEA rich-loading & stripper readiness (`P0` vs. `PAS` vs. `PAS′`)** | `#450` · `mea-stripper-readiness`, `mea-stripper-gates` | Reviewed, merged, closed; handed off to `MEA-Absorption-Column#120` | **Paper 1 / Dissertation candidate** (and column paper) | All-VLE (369 rows): P0 **34.7%** (−18.2% bias) → PAS′ **31.2%** (+4.0% bias); 373–393 K stripper **32.8% → 18.2%**; 360/360 bubble & 3,327 phase screens clean through 393.15 K; standalone MEA only (breaks unrefitted DEA/AMP) |
| **DEA high-T VLE, Arcis calorimetry & stripper check** | `#459` · `dea-stripper-extension` | Reviewed, merged, closed | **Paper 1 / Dissertation candidate** | 156 Kennard–Meisen (100–205 °C) + 277 Arcis rows; **525/525** phase screens through 403 K with **zero descents**; Fit A retains best Lawson 394 K holdout (**8.7%** vs. 26.3% D1) |
| **AMP calorimetry, ideal-gas $C_p$, ice SLE & e-NRTL check** | `#460` · `amp-stripper-extension` | Reviewed, merged, closed | **Paper 1 / Dissertation candidate** (also feeds Paper 2 CESAR1) | Fit A + Joback ideal-gas $C_p$ unlocks complete 30 wt% AMP duty (**2.48 GJ/t**); **beats all three e-NRTL models on Hartono 2020 total P (10.9% vs. 12.9–16.1%)**, **0.89 K** Fosbøl ice MAE, **0/18** phase descents (beats A1 on Morlando heat 17.0% vs. 31.0%) |
| **MDEA high-T audit & 403 K envelope** | `#461` · `amine-suite-stripper-blends` | Reviewed, merged, closed | **Paper 1 / Dissertation candidate** | **770/770** MDEA grid closes through 403.15 K, **45/45** TPD clean; Kuranov 413 K **4.7%** AARD, Merkley 389 K heat **0.4–7.6%** AARD (422 K: **3.7–8.6%**) |

---

## 2. Unified Round 4 stripper duty

The [unified packet](../../../analyses/amines/results/prototype/paper2-unified-packet/paper2_packet.json) contains 11 selected duty arms, two fitted comparisons and the two Jou diagnostics. The [unified ledger](../../../analyses/amines/results/prototype/paper2-unified-packet/README.md) records component duties, VLE and calorimetry data roles, four-solid crystallization results, and exact source receipts. The screen uses 40 °C and 5 kPa CO₂ in the absorber, 10 kPa CO₂ in the stripper and a 10 K exchanger approach. Duties rank by the 110 °C total and use the unloaded solvent mass basis.

| Selected arm (unloaded wt%) | 110 °C | 120 °C | 130 °C | Duty TPD |
|---|---:|---:|---:|---|
| AMP Fit A (30) | 2.565 | 2.480 | 2.404 | Clear 0/7 |
| MEA + MDEA three-pair (15/35) | 2.596† | 2.487† | 2.399† | Conditional 1/13 |
| DEA + MDEA zero fit (15/35) | 2.686 | 2.586 | 2.490 | Clear 0/13 |
| CESAR1 C4-heat (26.6/12.8) | 2.750 | 2.649 | 2.555 | Clear 0/27 |
| MEA + AMP zero fit (15/15) | 2.766 | 2.646 | 2.553 | Clear 0/13 |
| MEA PAS′ (30) | 2.793 | 2.656 | 2.557 | Clear 0/7 |
| MEA P0 (30) | 2.823 | 2.677 | 2.574 | Clear 0/7 |
| PZ Round 4 (30.1) | 2.876 | 2.779 | 2.714 | Clear 0/7 |
| DEA Fit A (30) | 2.911 | 2.800 | 2.710 | Clear 0/7 |
| MDEA Fit A (50) | 2.958 | 2.837 | 2.702 | Clear 0/7 |
| MDEA + PZ M0 (45/5) | 3.041 | 2.934 | 2.835 | Clear 0/7 |

Units are GJ/t CO₂. † The MEA + MDEA rich absorber TPD descent is −0.000353 RT. The 130 °C results carry reaction-law extrapolation. The PZ four-solid check at 40 °C and 100 kPa gives a largest log₁₀(Q/K) of −0.223 for ice at the rich state. Qualify rich-side PZ and CESAR1 claims because the four-solid basis omits H⁺PZCOO⁻·H₂O.

### Reviewed inputs and packet pointers

| Wave | Evidence | PR |
|---|---|---|
| 1 | [PZ Stage 1 refit and 3,893-state census](../../../analyses/pz/README.md) | [#472](https://github.com/tannerpolley/Amine-Thermodynamics/pull/472) |
| 1 | [PZ held-out pressure and Freeman Fig. 1 data](../../../analyses/amines/results/prototype/pz-heldout-benchmark/README.md) | [#468](https://github.com/tannerpolley/Amine-Thermodynamics/pull/468) |
| 1 | [Non-PZ blends packet](../../../analyses/amines/results/prototype/paper2-nonpz-blends/packet_nonpz_blends.json) | [#469](https://github.com/tannerpolley/Amine-Thermodynamics/pull/469) |
| 1 | [Frozen single-amine and #463 Jou packet](../../../analyses/amines/results/prototype/paper2-packet-and-salting-out/single_amine_packet.json) | [#471](https://github.com/tannerpolley/Amine-Thermodynamics/pull/471) |
| 2 | [PZ Round 4 benchmark and solid laws](../../../analyses/amines/results/prototype/pz-round4-benchmark-sle/packet_pz_round4.json) | [#473](https://github.com/tannerpolley/Amine-Thermodynamics/pull/473) |
| 2 | [CESAR1 Round 4 packet](../../../analyses/amines/results/prototype/paper2-cesar1-round4/packet_cesar1_round4.json) | [#475](https://github.com/tannerpolley/Amine-Thermodynamics/pull/475) |
| 2 | [MDEA + PZ Round 4 packet](../../../analyses/amines/results/prototype/paper2-mdeapz-round4/packet_mdeapz_round4.json) | [#474](https://github.com/tannerpolley/Amine-Thermodynamics/pull/474) |

---

## 3. December 4 Prototype Figure Inventory (Reviewed and Verified on `main`)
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
