# Low-Hanging Zero-Parameter Evaluation Suite (Paper 1 Frozen Models)

Prototype diagnostic evaluation of the four frozen Paper 1 ePC-SAFT models (`MEA`, `DEA`, `MDEA`, `AMP`, selected endpoints `A.json.gz` under `analyses/amines/results/move/{mea,dea,mdea,amp}/reported/fit/`) on the locked `epcsaft==0.1.2` wheel with **zero new fitting**.

- **Engine wheel:** `epcsaft==0.1.2`, commit `38fba6d496b64f932c3235359f86fc4ffa7393cf`, SHA-256 `9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1`
- **Frozen endpoint fingerprints:**
  - `MEA` Fit A: `7f9419ad5119` (`7f9419ad5119ba83c67859c2b5a21c76a842f6ac2c5c7665b5ef0c9de21c9ff7`)
  - `DEA` Fit A: `d2c1c83bc2ab` (`d2c1c83bc2abe3ea3c46d8032c02cb1e6b5cfc5ea44c002e0bd6daf9986061f6`)
  - `MDEA` Fit A: `d563c57d51bf` (`d563c57d51bf39ba0dad9c6f29ef3f0bbb1cbce88e93971a25cda08ad5f426fb`)
  - `AMP` Fit A: `24fae02a1c05` (`24fae02a1c05028bd0d07a41806bef71377c5701aebd38797d6579961915a419`)
- **Comparison prototype (Block 1.3 & 1.4 only):** `#450 PAS′` (`analyses/amines/results/prototype/mea-loading-error/parameters.csv`, `arm=PAS-prime, selected=True`)
- **Reproduce:**
  ```bash
  AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1 uv run --locked python analyses/amines/results/prototype/low-hanging-checks/run.py
  ```
  Observed runtime: **31.0 s** (single-threaded workers, 630/630 state evaluations converged; zero missed or unavailable equilibrium solves).

---

## Executive Takeaways

1. **Loaded MEA volatility predictions and AMP binary calibration replay are physically well behaved.** Unfitted loaded aqueous `MEA` water partial pressure (`Hilliard 2008`, 55 rows) is predicted to **2.87% AARD** (+2.00% bias), and `MEA` partial pressure to **31.98% AARD** (+0.74% bias, MAE 2.6 Pa). On binary aqueous `AMP` (`Hartono 2013` Table 3, 26 rows — **fitted calibration data** in `AMP Fit A`), replay reproduces `y_AMP` to **4.74% AARD** (+1.90% bias, MAE `0.00048`) and total bubble pressure to **1.08% AARD**, and the reactive zero-$\mathrm{CO}_2$ cross-check agrees with the neutral binary calculation to $\max |\Delta y_{\mathrm{AMP}}| = 8.1 \times 10^{-6}$.
2. **Independent `MEAH⁺Cl⁻` aqueous vapor pressure confirms physically sensible `MEAH⁺` hydration in Fit A—and serves as an out-of-sample guardrail against `#450 PAS′`.** Pairing `MEA` Fit A's `MEAH⁺` with Held (2014) `Cl⁻` from `analyses/amines/salt.py` at zero cation–anion interaction ($k_{\mathrm{MEAH}^+,\mathrm{Cl}^-} = 0$) reproduces all 105 `Lee & Lee (1998)` salt solutions (0.1–10.0 mol/kg, 25–60 °C) to **3.03% AARD** (-1.76% bias, RMSE `0.212 kPa`), and **1.01% AARD** at 40 °C. By contrast, `#450 PAS′` (propagating all coupled ion diameters alongside $k_{\mathrm{MEAH}^+,\mathrm{H}_2\mathrm{O}} = -0.5$ and $d_{\mathrm{Born}} = 4.5408\text{ \AA}$) degrades nearly 3× to **8.54% AARD** (-8.09% bias, RMSE `0.646 kPa`, max error `28.9%`) due to over-hydration of `MEAH⁺`.
3. **Physical CO₂ solubility in MEA exposes a real high-pressure salting-in limitation shared by Fit A and `#450 PAS′`.** Unloaded physical CO₂ Henry's constant (`N₂O` analogy, 23 rows) is underpredicted by **-29.8%** (unfitted $k_{\mathrm{CO}_2,\mathrm{MEA}} = 0$). In heavily loaded high-pressure MEA (`Wong 2016`, 1–60.8 bar, $\alpha = 0.48\text{–}1.10$), free molecular $\mathrm{CO}_2(\mathrm{aq})$ is predicted to **35.91% AARD** (-6.32% bias, RMSE `0.142 mol/L`) by Fit A and **33.47% AARD** (-19.66% bias, RMSE `0.102 mol/L`) by `#450 PAS′`. On a consistent gas-phase fugacity basis $f_{\mathrm{CO}_2}^V(T, P_{\mathrm{obs}})/c_{\mathrm{CO}_2,\mathrm{obs}}$, both models still underpredict loaded $H_c^{\mathrm{phys}}$ (**-69.82%** for Fit A, **-56.12%** for `PAS′`) and show salting-in rather than modest salting-out.
4. **Four-amine screening reproduces the expected engineering trade-offs.** Under a 40 °C ($p_{\mathrm{CO}_2} = 5\text{ kPa}$) to 120 °C ($p_{\mathrm{CO}_2} = 10\text{ kPa}$) swing ($\Delta T_{\mathrm{approach}} = 10\text{ K}$), `MEA 30 wt%` delivers the lowest total minimum reboiler duty (**2.68 GJ/t CO₂**) via the highest gravimetric capacity (`1.56 mol/kg`), `DEA 30 wt%` (**2.80 GJ/t**) and `MDEA 50 wt%` (**2.84 GJ/t**) trade lower desorption heat for higher sensible heat, and `AMP 30 wt%` achieves the highest molar capacity (`0.435 mol/mol`, `1.46 mol/kg`) and lowest combined $Q_{\mathrm{des}} + Q_{\mathrm{vap}}$ (**1.85 GJ/t** vs MEA's **2.13 GJ/t**), though `AMP` $C_{p,\mathrm{eq}}$ and $Q_{\mathrm{sens}}$ are unavailable because the frozen `AMP` model carries no ideal-gas $C_p$ record for `AMP`.
5. **Zero-parameter two-amine blends compile and solve cleanly out of the box—and confirm the exact cross-ion interaction identified by Austgen et al. (1991).** All five binary blends (`MEA+MDEA`, `DEA+MDEA`, `AMP+MDEA`, `MEA+AMP`, `DEA+AMP`, 11–12 species, 6–7 reactions) achieve **165/165 (100%) convergence** and **strict monotonicity** of $p_{\mathrm{CO}_2}(\alpha)$ at 40, 80, and 120 °C, with 29/30 TPD spot checks clean (1 weak dense descent in `DEA+AMP` at 40 °C, $\alpha = 0.50$, $\mathrm{TPD}/RT = -0.0115$). Against `Austgen et al. (1991)`, zero-parameter `DEA+MDEA` achieves **18.0% AARD** (14.8% at 40 °C), whereas zero-parameter `MEA+MDEA` overpredicts $p_{\mathrm{CO}_2}$ (**129.3% AARD**) directly because `MEA` Fit A carries $k_{\mathrm{MEACOO}^-,\mathrm{MEAH}^+} = -1.0$ while the zero-parameter cross-pair $k_{\mathrm{MEACOO}^-,\mathrm{MDEAH}^+} = 0$ removes carbamate stabilization when $\mathrm{MDEAH}^+$ replaces $\mathrm{MEAH}^+$.

---

## Block 1 — Pocket FPE / Dissertation Referee Checks

### 1.1 Loaded MEA & H₂O Volatility (`Hilliard 2008`, 55 rows)

File: `volatility_mea.csv` · Source: `data/reference/MEA/observations/vapor_liquid_equilibrium/Hilliard_2008_VLE.csv` (17, 30, 40 wt% nominal MEA using exact `source_molality_mol_per_kg_water`, 40 & 60 °C, $\alpha = 0.12\text{–}0.50$).  
**Convergence:** `55 passed / 0 missed / 0 unavailable`.

| Slice | $N$ | $p_{\mathrm{MEA}}$ AARD (%) | $p_{\mathrm{MEA}}$ Bias (%) | $p_{\mathrm{H}_2\mathrm{O}}$ AARD (%) | $p_{\mathrm{H}_2\mathrm{O}}$ Bias (%) | $p_{\mathrm{CO}_2}$ AARD (%) | $P_{\mathrm{tot}}$ AARD (%) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **All rows** | **55** | **31.98** | **+0.74** | **2.87** | **+2.00** | **22.00** | **5.23** |
| 40 °C | 36 | 28.66 | -15.32 | 1.09 | -0.24 | 18.24 | 2.97 |
| 60 °C | 19 | 38.28 | +31.15 | 6.26 | +6.24 | 29.13 | 9.51 |
| 17 wt% nominal | 12 | 30.85 | +0.34 | 3.41 | +2.66 | 38.91 | 5.24 |
| 30 wt% nominal | 31 | 30.51 | -7.82 | 1.90 | +0.67 | 8.06 | 2.24 |
| 40 wt% nominal | 12 | 36.92 | +23.25 | 4.84 | +4.76 | 41.09 | 12.93 |
| Low loading ($\alpha < 0.25$) | 17 | 32.24 | +31.64 | 2.79 | +1.59 | 25.29 | 2.82 |
| Mid loading ($0.25 \le \alpha < 0.40$) | 18 | 20.25 | +6.53 | 2.77 | +1.86 | 18.74 | 2.79 |
| High loading ($\alpha \ge 0.40$) | 20 | 42.32 | -30.75 | 3.05 | +2.47 | 22.14 | 9.47 |

**Interpretation:** Water partial pressure is reproduced within ~1.1% at 40 °C and ~6.3% at 60 °C (consistent with a slight positive water-activity bias at higher loading/temperature). Unfitted $p_{\mathrm{MEA}}$ tracks the correct millibar order of magnitude (MAE `0.0026 kPa` = 2.6 Pa) with near-zero overall bias (+0.74%), shifting from positive bias at low loading / 60 °C (+31%) to negative bias at high loading / 40 °C (-31%).

### 1.2 AMP Vapor-Phase Composition `y_AMP` (`Hartono 2013` Table 3, 26 rows — Fitted Calibration Replay)

File: `volatility_amp.csv` · Source: `analyses/amp_transfer/inputs/hartono-2013-table-3.csv` (binary aqueous AMP, $x_{\mathrm{AMP}} = 0.0228\text{–}0.3023$, 60–100 °C).  
**Role:** All 26 `y_AMP` and 26 `P` rows were included as **fitted** binary calibration observations in `AMP Fit A` (`group = "binary"`); this block reports calibration replay plus an out-of-sample reactive zero-$\mathrm{CO}_2$ consistency check.  
**Convergence:** `26 passed / 0 missed / 0 unavailable`. Reactive zero-CO₂ cross-check (`R1` + `AMP-dissociation`) converged on `26/26` rows with max $|\Delta y_{\mathrm{AMP}}| = 8.1 \times 10^{-6}$ (immaterial).

| Temperature | $N$ | $y_{\mathrm{AMP}}$ AARD (%) | $y_{\mathrm{AMP}}$ Bias (%) | $y_{\mathrm{AMP}}$ MAE | $P$ AARD (%) | $P$ Bias (%) |
|---|---:|---:|---:|---:|---:|---:|
| **All rows** | **26** | **4.74** | **+1.90** | **0.00048** | **1.08** | **+1.08** |
| 60 °C | 9 | 6.31 | +6.31 | 0.00047 | 0.67 | +0.67 |
| 80 °C | 6 | 4.77 | +3.26 | 0.00045 | 1.13 | +1.13 |
| 100 °C | 11 | 3.44 | -2.44 | 0.00052 | 1.39 | +1.39 |

### 1.3 Physical CO₂ Solubility & Free CO₂(aq) in MEA (`Wong 2016` & `N₂O` Analogy)

File: `physical_co2.csv` · Sources:
- **Loaded 30 wt% MEA:** `data/reference/MEA/observations/liquid_speciation/Wong_2016_physical_CO2_solubility_30wt.csv` (29 rows, 303.15–323.15 K, 1.0–60.8 bar, $\alpha = 0.479\text{–}1.099$; note the source solution contains $0.517\text{ mol/kg}$ $\mathrm{NaClO}_4$ internal standard omitted from the 9-species model).
- **Unloaded MEA–H₂O:** `data/reference/MEA/physical_solubility/CO2_physical_from_N2O.csv` (23 rows: 7 `Hartono 2014` at 30 wt%, 298.4–360.3 K; 16 `Xu 2018` at 12.2–48.8 wt%, 293.2–323.2 K; evaluated as infinite-dilution neutral CO₂ Henry's constant at 101.325 kPa).

**Convergence:** `29/29` Wong rows and `23/23` N₂O rows passed for both `MEA Fit A` and `#450 PAS′` (`0 missed / 0 unavailable`).

| Dataset & Quantity | $N$ | Fit A AARD (%) | Fit A Bias (%) | `#450 PAS′` AARD (%) | `#450 PAS′` Bias (%) |
|---|---:|---:|---:|---:|---:|
| **Wong (2016) free $\mathrm{CO}_2(\mathrm{aq})$ [mol/L] — all** | **29** | **35.91** | **-6.32** | **33.47** | **-19.66** |
| Wong (2016) free $\mathrm{CO}_2(\mathrm{aq})$ — 30 °C | 9 | 49.83 | +33.99 | 30.25 | +11.74 |
| Wong (2016) free $\mathrm{CO}_2(\mathrm{aq})$ — 40 °C | 10 | 27.19 | -16.82 | 29.97 | -27.70 |
| Wong (2016) free $\mathrm{CO}_2(\mathrm{aq})$ — 50 °C | 10 | 32.09 | -32.09 | 39.87 | -39.87 |
| Wong (2016) loaded $H_c^{\mathrm{phys}} = f_{\mathrm{CO}_2}^L / c_{\mathrm{CO}_2}$ vs. fugacity-corrected $f_{\mathrm{CO}_2}^V / c_{\mathrm{CO}_2,\mathrm{obs}}$ [$\mathrm{Pa\,m^3/mol}$] | 29 | 69.82 | -69.82 | 56.12 | -56.12 |
| Wong (2016) loaded $H_c^{\mathrm{phys}}$ vs. printed apparent $P_{\mathrm{cell}} / c_{\mathrm{CO}_2,\mathrm{obs}}$ [$\mathrm{Pa\,m^3/mol}$] | 29 | 72.37 | -72.37 | 60.36 | -60.36 |
| **Unloaded N₂O-analogy $H_c^{\mathrm{phys}}$ [$\mathrm{Pa\,m^3/mol}$] — all** | **23** | **29.81** | **-29.81** | **29.87** | **-29.87** |
| Unloaded N₂O-analogy $H_x^{\mathrm{phys}}$ [Pa] — all | 23 | 29.95 | -29.95 | 30.02 | -30.02 |
| Unloaded `Hartono 2014` (30 wt%) $H_c^{\mathrm{phys}}$ | 7 | 35.93 | -35.93 | 35.95 | -35.95 |
| Unloaded `Hartono 2014` SI primary $H_x^{\mathrm{phys}}$ | 7 | 34.62 | -34.62 | 34.65 | -34.65 |
| Unloaded `Xu 2018` (12–49 wt%) $H_c^{\mathrm{phys}}$ | 16 | 27.13 | -27.13 | 27.21 | -27.21 |

**Diagnosis:** Unloaded CO₂ physical solubility is systematically too high ($H_c^{\mathrm{phys}}$ ~30% too low) because $k_{\mathrm{CO}_2,\mathrm{MEA}} = 0$ is unfitted. Note on thermodynamic basis for Wong (2016) Table 3: Wong prints apparent $P_{\mathrm{cell}}/c_{\mathrm{CO}_2}$ (`3621–6596 Pa·m³/mol`) without a gas-phase fugacity coefficient $\phi_{\mathrm{CO}_2}^V$ correction (pure-$\mathrm{CO}_2$ $\phi_{\mathrm{CO}_2}^V$ falls to `0.718–0.772` at `50–60.8 bar`). On a consistent fugacity basis $f_{\mathrm{CO}_2}^V(T, P_{\mathrm{obs}})/c_{\mathrm{CO}_2,\mathrm{obs}}$, Wong's isotherms change only modestly with pressure/loading (`3554 → 3634 Pa·m³/mol` at 303.15 K, `3688 → 4306` at 313.15 K, `4331 → 5089` at 323.15 K), whereas Fit A with zero CO₂–ion $k_{ij}$ values predicts net **salting-in** (`1223 → 765 Pa·m³/mol` at 303.15 K, `1586 → 1022` at 313.15 K, `2089 → 1360` at 323.15 K), driving high-loading bubble $p_{\mathrm{CO}_2}$ ~4–5× below the 10–60 bar measurements. With all coupled ion diameters properly propagated (verified against `#450` `dugas.csv` to $\le 9.6 \times 10^{-6}$ relative), `#450 PAS′` tracks Wong free $\mathrm{CO}_2(\mathrm{aq})$ slightly closer than Fit A (`33.47%` vs. `35.91%` AARD, RMSE `0.102` vs. `0.142 mol/L`) while sharing the same high-pressure salting-in offset (`-56.12%` on fugacity-basis $H_c^{\mathrm{phys}}$).

### 1.4 Independent `MEAH⁺Cl⁻` Aqueous Vapor Pressure (`Lee & Lee 1998`, 110 rows)

File: `meahcl_vp.csv` · Source: `data/reference/MEA/observations/ionic_activity/lee_lee_1998_mea_hcl_vapor_pressure.csv` (5 pure-water reference rows + 105 aqueous $\mathrm{MEAH}^+\mathrm{Cl}^-$ rows, $m = 0.097\text{–}10.014\text{ mol/kg}$, 298.15–333.15 K).  
**Parameterization (zero fitted salt parameters):** `water` and `MEAH⁺` (including $k_{\mathrm{MEAH}^+,\mathrm{H}_2\mathrm{O}}(T)$) taken verbatim from `MEA` Fit A; `Cl⁻` ($\sigma = 2.756\text{ \AA}$, $u/k = 170\text{ K}$, $d_{\mathrm{pack}} = 0.88\sigma$, $d_{\mathrm{DH}} = d_{\mathrm{Born}} = \sigma$, $k_{\mathrm{Cl}^-,\mathrm{H}_2\mathrm{O}} = -0.25$) taken verbatim from `analyses/amines/salt.py` (Held 2014 Table 2 strategy 2 & Table 3 on the salt-anchored Born base); $k_{\mathrm{MEAH}^+,\mathrm{Cl}^-} = 0$.  
**Convergence:** `110 passed / 0 missed / 0 unavailable`.

| Slice | $N$ | Fit A $P$ AARD (%) | Fit A $P$ Bias (%) | Fit A RMSE (kPa) |
|---|---:|---:|---:|---:|
| **All rows (incl. pure water)** | **110** | **2.90** | **-1.68** | **0.207** |
| **Salt solutions ($m > 0$)** | **105** | **3.03** | **-1.76** | **0.212** |
| Salt solutions water activity $a_w = P / P_{\mathrm{sat}}$ | 105 | 2.98 | -1.83 | 0.037 (dimless) |
| Salt solutions (`#450 PAS′` `MEAH⁺`, $k_{\mathrm{MEAH}^+,\mathrm{Cl}^-}=0$) | 105 | **8.54** | **-8.09** | **0.646** |
| Pure water reference ($m = 0$) | 5 | 0.13 | +0.07 | 0.022 |
| Dilute ($0 < m < 1\text{ mol/kg}$) | 11 | 1.50 | +1.50 | 0.174 |
| Moderate ($1 \le m < 5\text{ mol/kg}$) | 41 | 1.83 | -1.07 | 0.137 |
| Concentrated ($m \ge 5\text{ mol/kg}$) | 53 | 4.28 | -2.97 | 0.261 |
| 25 °C (extrapolated below 40 °C fit window) | 21 | 7.23 | -7.12 | 0.228 |
| 30 °C | 21 | 3.77 | -3.29 | 0.144 |
| 40 °C | 21 | 1.01 | -0.24 | 0.074 |
| 50 °C | 21 | 1.21 | +1.18 | 0.143 |
| 60 °C | 21 | 1.94 | +0.67 | 0.354 |

---

## Block 2 — Four-Amine Engineering Screening Comparison

File: `engineering_screening.csv` (138 grid points: 11 loadings $\alpha \in [0.05, 0.55]$ for 30 wt% MEA/DEA/AMP and 18 loadings $\alpha \in [0.05, 0.90]$ for 30 & 50 wt% MDEA, each at 40 °C and 120 °C).  
**Convergence:** `138/138` bubble & caloric states passed (`0 missed / 0 unavailable`); `AMP` $C_{p,\mathrm{eq}}$ is explicitly flagged unavailable because the frozen `AMP` caloric record contains no ideal-gas $C_p^{\mathrm{ig}}(T)$ correlation for `aminomethylpropanol` (its exact differential and integrated $\Delta H_{\mathrm{abs}}$ are invariant to the amine's ideal-gas gauge and are computed cleanly).

**Swing and reboiler-duty definitions:**
- **Rich state:** equilibrium loading $\alpha_{\mathrm{rich}}$ at absorber bottom $T_{\mathrm{abs}} = 40\,^\circ\text{C}$ ($313.15\text{ K}$) and $p_{\mathrm{CO}_2} = 5.0\text{ kPa}$.
- **Lean state:** equilibrium loading $\alpha_{\mathrm{lean}}$ at stripper bottom $T_{\mathrm{strip}} = 120\,^\circ\text{C}$ ($393.15\text{ K}$) and $p_{\mathrm{CO}_2} = 10.0\text{ kPa}$.
- **Working capacity:** $\Delta\alpha = \alpha_{\mathrm{rich}} - \alpha_{\mathrm{lean}}$ [mol CO₂/mol amine] and $\Delta C = \Delta\alpha \cdot (w_{\mathrm{amine}}/M_{\mathrm{amine}})$ [mol CO₂/kg unloaded solvent].
- **$Q_{\mathrm{des}}$:** exact integrated desorption enthalpy across $[\alpha_{\mathrm{lean}}, \alpha_{\mathrm{rich}}]$ at $120\,^\circ\text{C}$ from `SystemEnthalpy` minus pure CO₂ vapor enthalpy, divided by $M_{\mathrm{CO}_2}$.
- **$Q_{\mathrm{sens}}$:** $\bar{C}_{p,\mathrm{eq}}(\alpha_{\mathrm{mid}}, 80\,^\circ\text{C}) \cdot \Delta T_{\mathrm{approach}} \cdot (m_{\mathrm{loaded,mid}} / \Delta n_{\mathrm{CO}_2}) / M_{\mathrm{CO}_2}$ with $\Delta T_{\mathrm{approach}} = 10\text{ K}$.
- **$Q_{\mathrm{vap}}$:** minimum stripping-steam duty $(y_{\mathrm{H}_2\mathrm{O}}/y_{\mathrm{CO}_2})_{\mathrm{rich}, 120\,^\circ\text{C}} \cdot \Delta H_{\mathrm{vap},\mathrm{H}_2\mathrm{O}}(120\,^\circ\text{C}) / M_{\mathrm{CO}_2}$, using model pure-water $\Delta H_{\mathrm{vap},\mathrm{H}_2\mathrm{O}}(120\,^\circ\text{C}) = 40.045\text{ kJ/mol}$ ($P_{\mathrm{sat}} = 198.34\text{ kPa}$).

| Solvent | $\alpha_{\mathrm{lean}}$ | $\alpha_{\mathrm{rich}}$ | $\Delta\alpha$ (mol/mol) | $\Delta C$ (mol/kg) | $\Delta H_{\mathrm{abs}}^{\mathrm{mid}}$ 40 / 120 °C (kJ/mol) | $\Delta H_{\mathrm{des}}^{\mathrm{int}}$ 120 °C (kJ/mol) | $C_{p,\mathrm{eq}}^{\mathrm{mid}}$ 80 °C (kJ/kg·K) | $y_{\mathrm{H}_2\mathrm{O}}/y_{\mathrm{CO}_2}$ (120 °C rich / lean) | $y_{\mathrm{amine}}$ (120 °C rich / lean) | $Q_{\mathrm{des}}$ | $Q_{\mathrm{sens}}$ | $Q_{\mathrm{vap}}$ | $Q_{\mathrm{reb}}$ (GJ/t CO₂) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **MEA 30 wt%** | 0.217 | 0.534 | 0.317 | **1.557** | -82.6 / -84.7 | 80.3 | 3.49 | 0.331 / 17.3 | $2.3\times10^{-4}$ / $4.0\times10^{-3}$ | 1.824 | 0.551 | 0.301 | **2.677** |
| **DEA 30 wt%** | 0.070 | 0.419 | 0.349 | 0.995 | -63.3 / -71.2 | 70.8 | 3.92 | 0.295 / 18.1 | $3.7\times10^{-6}$ / $2.6\times10^{-5}$ | 1.609 | 0.923 | 0.268 | **2.800** |
| **MDEA 30 wt%** | 0.028 | 0.245 | 0.216 | 0.544 | -47.4 / -63.0 | 63.1 | 3.73 | 0.479 / 19.0 | $1.4\times10^{-4}$ / $4.6\times10^{-4}$ | 1.435 | 1.582 | 0.436 | **3.453** |
| **MDEA 50 wt%** | 0.016 | 0.193 | 0.177 | 0.743 | -51.1 / -64.2 | 64.6 | 3.42 | 0.333 / 18.1 | $1.9\times10^{-4}$ / $7.6\times10^{-4}$ | 1.468 | 1.066 | 0.303 | **2.837** |
| **AMP 30 wt%** | 0.072 | 0.507 | **0.435** | 1.464 | -57.9 / -70.2 | 69.5 | *unavail.* | 0.296 / 18.6 | $1.4\times10^{-3}$ / $1.2\times10^{-2}$ | 1.578 | *unavail.* | 0.270 | *unavail.* ($Q_{\mathrm{des}}+Q_{\mathrm{vap}}=1.848$) |

*(Sensitivity note: evaluating $Q_{\mathrm{vap}}$ at stripper top $T = 110\,^\circ\text{C}$ raises $Q_{\mathrm{vap}}$ modestly by `+0.04` to `+0.08 GJ/t CO₂` across all five solvents—e.g. `0.345` for MEA, `0.323` for DEA, `0.358` for MDEA 50 wt%, `0.321` for AMP.)*

---

## Block 3 — Zero-Parameter Binary Amine Blend Smoke Test

### 3.1 Compilation, Convergence, Monotonicity & TPD Spot Checks (15 wt% + 15 wt% Aqueous Blends)

File: `blend_smoke_grid.csv` · Shared salt-anchored base verified bit-for-bit identical across all four endpoints (`water`, `CO₂`, `HCO₃⁻`, `CO₃²⁻`, `H₃O⁺`, `OH⁻`, their pairs, and `R1`–`R3`). All cross-amine $k_{ij} = 0$, dual-carbamate blends (`MEA+AMP`, `DEA+AMP`) retain distinct carbamate anions, and associating cross-amine pairs use zero-parameter Wolbach–Sandler combining rules (with same-sign ion-ion pairs excluded).  
Grid: $\alpha \in [0.05, 0.55]$ (step 0.05) at 40, 80, 120 °C (33 states/blend = 165 total). TPD spot checks: native `eq.stability_test` on the liquid parent at $P = \max(1\text{ bar}, 1.05\,P_{\mathrm{bub}})$ for $\alpha \in \{0.10, 0.30, 0.50\}$ at 40 & 120 °C (6 checks/blend = 30 total).

| Blend | Species / Rxns | Converged | Strictly Monotone $p_{\mathrm{CO}_2}(\alpha)$ (40 / 80 / 120 °C) | TPD Spot Checks | TPD Dense Descents | TPD Gas Descents | TPD Unresolved Trials |
|---|---:|---:|---|---:|---:|---:|---:|
| `MEA+MDEA` | 11 / 6 | 33 / 33 | Yes / Yes / Yes | 6 / 6 | 0 | 0 | 0 |
| `DEA+MDEA` | 11 / 6 | 33 / 33 | Yes / Yes / Yes | 6 / 6 | 0 | 0 | 0 |
| `AMP+MDEA` | 11 / 6 | 33 / 33 | Yes / Yes / Yes | 6 / 6 | 0 | 0 | 0 |
| `MEA+AMP` | 12 / 7 | 33 / 33 | Yes / Yes / Yes | 6 / 6 | 0 | 0 | 0 |
| `DEA+AMP` | 12 / 7 | 33 / 33 | Yes / Yes / Yes | 6 / 6 | **1** (40 °C, $\alpha=0.50$, $\mathrm{TPD}/RT = -0.0115$) | 0 | 0 |
| **Total** | — | **165 / 165** | **15 / 15 isotherms** | **30 / 30** | **1** | **0** | **0** |

### 3.2 Published Blend VLE Benchmark (`Austgen, Rochelle & Chen 1991`, Tables III & IV)

File: `blend_austgen_check.csv` · Source: Austgen, Rochelle & Chen, *Ind. Eng. Chem. Res.* **30**(3), 543–555 (1991), p. 545 (verified directly against Zotero PDF `UNTA6KIT`, SHA-256 `8c0a6a57e5...`).  
Molarity-to-molality conversion: 2.0 kmol/m³ MDEA + 2.0 kmol/m³ second amine (CO₂-free) solved at 298.15 K, 1 atm from the zero-parameter binary neutral liquid density (`MEA+MDEA`: 11.95 wt% MEA + 23.32 wt% MDEA, $\rho = 1022.0\text{ kg/m}^3$; `DEA+MDEA`: 20.07 wt% DEA + 22.75 wt% MDEA, $\rho = 1047.5\text{ kg/m}^3$). Evaluated at mean loading of duplicate samples (`sample 1`, `sample 2`) with both zero-parameter Wolbach–Sandler amine–amine cross-association (`WS`) and without amine–amine cross-association (`noCA`).  
**Convergence:** `32 passed / 0 missed / 0 unavailable`.

| Dataset (2.0 M + 2.0 M) | $N$ | WS AARD (%) | WS Bias (%) | WS 40 °C AARD (%) | WS 80 °C AARD (%) | noCA AARD (%) | noCA Bias (%) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Table III: `MEA+MDEA`** (0.05–313 kPa) | 16 | **129.3** | +118.3 | 155.0 ($n=10$) | 86.5 ($n=6$) | 127.0 | +104.2 |
| **Table IV: `DEA+MDEA`** (0.14–309 kPa) | 16 | **18.0** | -17.1 | **14.8** ($n=10$) | 23.2 ($n=6$) | 33.3 | -33.3 |

**Why `DEA+MDEA` works at 18% AARD with zero blend parameters while `MEA+MDEA` overpredicts by +118%:**
- In frozen `DEA` Fit A, the single-amine carbamate–cation interaction is already $k_{\mathrm{DEACOO}^-,\mathrm{DEAH}^+} = 0.0$. Setting the cross-pair $k_{\mathrm{DEACOO}^-,\mathrm{MDEAH}^+} = 0.0$ is therefore consistent with `DEA`'s own baseline, and adding standard Wolbach–Sandler cross-association between `DEA`/`DEAH⁺` and `MDEA`/`MDEAH⁺` cuts AARD nearly in half (33.3% → **18.0%**).
- In frozen `MEA` Fit A, the single-amine carbamate–cation interaction sits at the attractive bound $k_{\mathrm{MEACOO}^-,\mathrm{MEAH}^+} = -1.0$. Setting the cross-pair $k_{\mathrm{MEACOO}^-,\mathrm{MDEAH}^+} = 0.0$ removes that stabilization whenever $\mathrm{MDEAH}^+$ serves as counter-cation to $\mathrm{MEACOO}^-$, destabilizing MEA carbamate and pushing predicted $p_{\mathrm{CO}_2}$ 2–4× too high across intermediate-to-high loadings ($\alpha = 0.25\text{–}0.78$). This directly mirrors Austgen et al. (1991, p. 545), who noted that the $\mathrm{MDEAH}^+\text{–}\mathrm{MEACOO}^-$ cross-ion-pair interaction is the unique binary blend degree of freedom governing `MEA+MDEA`.

---

## Retained Artifacts

- [run.py](run.py) — Self-contained evaluation script for Blocks 1–3.
- [summary.json](summary.json) — Machine-readable summary of all metrics, fingerprints, and counts.
- [volatility_mea.csv](volatility_mea.csv) — 55 rows (`Hilliard 2008` $p_{\mathrm{MEA}}$, $p_{\mathrm{H}_2\mathrm{O}}$, $p_{\mathrm{CO}_2}$, $P_{\mathrm{tot}}$).
- [volatility_amp.csv](volatility_amp.csv) — 26 rows (`Hartono 2013` Table 3 $y_{\mathrm{AMP}}$ and $P$, plus reactive cross-check).
- [physical_co2.csv](physical_co2.csv) — 104 rows (`Wong 2016` 29 rows + `N₂O` analogy 23 rows × `{FitA, PAS_prime}`).
- [meahcl_vp.csv](meahcl_vp.csv) — 110 rows (`Lee & Lee 1998` $\mathrm{MEAH}^+\mathrm{Cl}^-$ vapor pressure and $a_w$ for Fit A and `PAS′`).
- [engineering_screening.csv](engineering_screening.csv) — 138 rows across 5 solvent cases at 40 °C and 120 °C.
- [blend_smoke_grid.csv](blend_smoke_grid.csv) — 165 rows across 5 binary blends + 30 TPD spot checks.
- [blend_austgen_check.csv](blend_austgen_check.csv) — 32 rows (`Austgen et al. 1991` Tables III & IV, `WS` and `noCA`).
