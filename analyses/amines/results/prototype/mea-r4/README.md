# Releasing MEA carbamate hydrolysis (R4) in the loading-error refit

Releasing MEA’s carbamate-hydrolysis equilibrium constant (`R4`: $\mathrm{MEACOO^- + H_2O \rightleftharpoons HCO_3^- + MEA}$) in the two-coordinate release lowers the 417-row PAS′ weighted objective by 8.0% (`237.6898` to `218.6061`). **The pressure trade-off persists with the tested bounds, observations and weights.** Original Hilliard AARD only falls from `23.0%` to `19.5%` (`2.35×` P0 and `2.29×` P0′, still exceeding #450’s factor-of-two target), while original Jou AARD falls from `36.8%` to `30.6%` (`1.72×` P0 and `1.69×` P0′ on GC-first coordinates; `2.11×` P0 and `1.99×` P0′ on retained coordinates). Pooled stripper AARD stays flat (`23.2%`), while absorber AARD worsens from `17.4%` to `22.2%`, Dugas AARD rises from `24.4%` to `28.3%` (`−57.4%` at 313.15 K and `−38.5%` at 333.15 K at $\alpha = 0.496$), and heat capacity ($C_p$) RMSE rises from `3.21` to `4.16 J/(mol-feed K)`. The R4 constant term runs directly to its lower bound ($\Delta\ln K_4(313.15\text{ K}) = -3.000$, $A_4$ coordinate `−0.849`, outward gradient `+5.80`) and carbamate diameter hits its `5.8 Å` upper bound.

The objective reduction comes primarily from the nine high-pressure additional Jou 1995 stripper rows above 1 MPa (`−23.30` in cost, AARD `54.8%` → `33.2%`), NMR speciation (`−5.69` across `common149` and `restored species`, recovering P0 levels), original Hilliard and Jou pressures (`−1.88`), and Vinjarapu absorption heats (`−1.29`), while absorber pressures (`+4.55`), canonical stripper pressures (`+4.42`), and $C_p$ (`+5.45`) degrade.

## Fit definition

PAS′-R4 uses the exact 417 fitted rows, loading-uncertainty weights, GC-first Jou rule, and original 11-parameter bounds of [PAS′](../mea-loading-error/README.md#loading-error-refits), evaluated with [Engine wheel W](https://github.com/tannerpolley/epcsaft/commit/c8867574c4d1dc4f9f35ff9f2186a13c3208c1d3) (SHA-256 `48309bb7e9ccbab1f436c4e294a873e745c368bbe57e8cf14f113ad75cbb574c`). Two R4 coordinates are added on the common-molality basis relative to the fixed MEA starting correlation of [Tong et al. (2012) / Aroua et al. (1999)](../../../../../data/reference/MEA/manifests/chemical_reaction_source_contract.json#L126-L150) ($A_4^{(0)} = 2.151$, $B_4^{(0)} = -1545.3\text{ K}$, $\Delta H^\circ_{\mathrm{R4},0} = +12.85\text{ kJ/mol}$):

- `reaction:R4:a` in `[−0.849, 5.151]` ($\Delta\ln K_4(313.15\text{ K}) \in [-3.0, +3.0]$, scale `1.0`), matching the $\pm 3$ log-unit freedom used in the DEA fit;
- `reaction:R4:enthalpy_shift` ($\delta h$) at `pivot_temperature = 313.15 K` in `[−10000, +30000]` J/mol (scale `1000.0`), covering $\Delta H^\circ_{\mathrm{R4}} \in [+2.85, +42.85]\text{ kJ/mol}$ (analogous to DEA’s ~40 kJ/mol endothermic carbamate hydrolysis range).

Tong's Table 5 lists the range of the frozen R4 correlation through 323 K (323.15 K in the source contract). Aroua's primary paper reports measurements through 328 K. The stripper temperatures exceed both ranges. [Tong, Table 5](https://doi.org/10.1016/j.ijggc.2011.11.005) · [Aroua, abstract and Table 3](https://doi.org/10.1021/je980290n)

Three starts ran sequentially on cores 0–2 (`taskset -c 0-2`, `AGENT_HEAVY_CORES=3`, `OMP_NUM_THREADS=1`): the selected `PAS-prime` endpoint with R4 unshifted, the reported `E` endpoint with R4 unshifted, and `R4-shifted` (`PAS-prime` EOS parameters with $\Delta\ln K_4(313.15\text{ K}) = -1.5$ and $\delta h = +15\text{ kJ/mol}$).

## Pressure results

All pressure scores use the same GC-first coordinates at nominal 30 wt% MEA except for Kiepe's amine-free CO₂–water binary total pressures. Absorber covers 313–333 K and $\alpha = 0.35\text{–}0.50$; stripper covers 373.15–393.15 K. Each cell gives AARD / signed bias in percent (`100 × (calculated − observed) / observed`). All other rows use $\mathrm{CO_2}$ partial pressure.

| Arm | Start | Rows | Objective |
| --- | --- | ---: | ---: |
| P0 | E | 307 | 152.9324 |
| PAS′ | E | 417 | 237.6898 |
| PAS″ | E | 417 | 221.3052 |
| PAS′w | PAS′ endpoint | 417 | 216.9213 |
| PAS′-R4 | PAS′ endpoint | 417 | 218.6061 |

| Group | Source | N | P0 | PAS′ | PAS″ | PAS′w | PAS′-R4 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Absorber | All rows | 23 | 34.7 / -34.1 | 17.4 / -12.1 | 16.6 / -8.8 | 23.3 / -12.5 | 22.2 / -15.3 |
| Absorber | Aronu | 15 | 37.0 / -37.0 | 16.9 / -14.6 | 15.8 / -11.3 | 22.6 / -16.4 | 21.8 / -18.5 |
| Absorber | Idris | 6 | 21.6 / -19.2 | 12.2 / +2.2 | 12.7 / +6.1 | 17.3 / +8.5 | 15.5 / +2.8 |
| Absorber | Wagner | 2 | 56.6 / -56.6 | 36.7 / -36.7 | 33.9 / -33.9 | 46.3 / -46.3 | 45.6 / -45.6 |
| Stripper | All rows | 87 | 35.2 / -31.3 | 23.2 / -4.6 | 23.5 / -0.8 | 19.9 / -5.2 | 23.2 / -2.6 |
| Stripper | Jou | 29 | 35.9 / -26.6 | 37.8 / -0.9 | 40.8 / +3.4 | 27.4 / +1.4 | 30.4 / +9.2 |
| Stripper | Ma’mun | 19 | 38.7 / -38.7 | 14.1 / -14.1 | 10.5 / -10.3 | 13.2 / -13.2 | 19.7 / -19.7 |
| Stripper | Tong | 12 | 37.9 / -37.9 | 13.7 / -11.3 | 12.1 / -8.4 | 15.0 / -14.6 | 17.2 / -11.9 |
| Stripper | Wagner | 12 | 28.4 / -28.4 | 11.2 / -0.6 | 12.2 / +4.5 | 12.6 / +0.2 | 11.8 / -2.5 |
| Stripper | Xu | 15 | 32.5 / -28.0 | 23.6 / +2.1 | 24.5 / +5.0 | 23.7 / -4.5 | 27.5 / +3.6 |
| Original fitted | Hilliard | 30 | 8.3 / -3.7 | 23.0 / +21.0 | 27.1 / +27.0 | 20.4 / +18.9 | 19.5 / +19.3 |
| Original fitted | Jou | 17 | 17.8 / +5.9 | 36.8 / +34.6 | 42.7 / +41.1 | 36.8 / +34.0 | 30.6 / +28.8 |
| Original fitted | Kiepe | 39 | 2.7 / +0.3 | 2.7 / +0.3 | 2.7 / +0.3 | 2.7 / +0.3 | 2.7 / +0.3 |
| Dugas | All states | 6 | 42.1 / -42.1 | 24.4 / -22.2 | 22.7 / -19.1 | 29.6 / -23.7 | 28.3 / -24.7 |

On the nine high-pressure additional Jou 1995 stripper rows (>1 MPa), AARD drops from `54.8%` in PAS′ (`−54.8%` bias) to `33.2%` in PAS′-R4 (`−33.2%` bias), whereas canonical stripper sources worsen (Ma’mun `14.1%` → `19.7%`, Tong `13.7%` → `17.2%`, Xu `23.6%` → `27.5%`). [Exact pressure values](pressure.csv) · [Group and source scores](pressure-summary.csv) · [Reference arms](../mea-loading-error/pressure-summary.csv)

![Pressure AARD by group and signed Dugas deviations at six states](pressure-comparison.png)

## R4 thermodynamic shift and non-pressure properties

Releasing R4 shifts `reaction:R4:a` to its lower bound (`−0.849`, $\Delta\ln K_4(313.15\text{ K}) = -3.000$, $K_4 / K_4^{(0)} = 0.0498$) with a modest endothermic enthalpy increment ($\delta h = +2196.6 \pm 1740.6\text{ J/mol}$, $\Delta H^\circ_{\mathrm{R4}} = 15.04\text{ kJ/mol}$ vs. $12.85\text{ kJ/mol}$ in Aroua/Tong and $30.22\text{ kJ/mol}$ in [Austgen et al., Table V](../../../../../docs/ePC-SAFT/mea-reaction-and-sentinel-primary-source-audit.md#L50) on Austgen’s mole-fraction/pure-MEA basis). The fitted `MEACOO⁻–water kᵢⱼ` shifts from `−0.0259` in PAS′ to `−0.3255` in PAS′-R4 as compensation for the 20× lower fitted $K_4$ in this objective, which includes NMR speciation. Bulk carbamate stays nearly unchanged and $C_p$ agreement worsens. The result characterizes the fitted parameter trade-off.

| Arm | $A_4$ (completed) | $B_4$ (K) | $\Delta\ln K_4$ (313.15 K) | $K_4/K_4^{(0)}$ (313.15 K) | $\Delta\ln K_4$ (393.15 K) | $\delta h$ (J/mol) | $\Delta H^\circ_{\mathrm{R4}}$ (kJ/mol) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| P0 / PAS′ (fixed) | 2.15100 | −1545.30 | 0.0000 | 1.0000 | 0.0000 | 0.0 | 12.85 |
| PAS′-R4 (selected) | −0.00533 | −1809.50 | −3.0000 (lower) | 0.0498 | −2.8283 | +2196.6 ± 1740.6 | 15.04 |

Non-pressure objective contributions and root-mean-square errors (selected starts):

| Property group | Subgroup | N | Unit | P0 cost (RMSE) | PAS′ cost (RMSE) | PAS′w cost | PAS′-R4 cost (RMSE) |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: |
| NMR mole fraction (`common149`) | All rows | 94 | 1 | 18.26 (0.00274) | 22.84 (0.00298) | 21.87 | 17.97 (0.00277) |
| — `MEACOO⁻` | — | 36 | 1 | 4.79 (0.00228) | 5.93 (0.00255) | 5.89 | 4.95 (0.00229) |
| — `MEA` | — | 18 | 1 | 8.02 (0.00353) | 12.03 (0.00408) | 11.04 | 7.98 (0.00365) |
| — `MEAH⁺` | — | 18 | 1 | 4.08 (0.00363) | 4.02 (0.00361) | 4.02 | 4.05 (0.00363) |
| — `MEA + MEAH⁺` | — | 18 | 1 | 0.32 (0.00167) | 0.43 (0.00192) | 0.40 | 0.34 (0.00174) |
| — `HCO₃⁻` | — | 4 | 1 | 1.05 (0.00112) | 0.43 (0.00066) | 0.52 | 0.65 (0.00085) |
| NMR (`restored species`) | All rows | 7 | 1 | 2.66 (0.00359) | 3.42 (0.00395) | 3.12 | 2.60 (0.00357) |
| Jakobsen NMR ratio | All rows | 6 | 1 | 12.30 (0.04559) | 14.17 (0.04417) | 15.63 | 13.18 (0.04472) |
| Vinjarapu absorption heat | All rows | 8 | J/mol | 1.40 (1958) | 4.32 (3423) | 3.97 | 3.04 (2859) |
| Heat capacity ($C_p$) | All rows | 4 | J/(mol-feed K) | 7.11 (3.089) | 7.76 (3.214) | 8.77 | 13.21 (4.156) |
| Loaded density | All rows | 47 | kg/m³ | 0.38 (1.843) | 0.66 (2.261) | 0.60 | 0.43 (1.839) |
| CO₂-free density | All rows | 5 | kg/m³ | 13.65 (0.370) | 14.94 (0.387) | 14.09 | 14.88 (0.386) |
| Cai binary VLE ($x$, $T$) | All rows | 50 | 1, K | 91.55 (0.0204, 1.78) | 91.62 (0.0204, 1.79) | 91.63 | 91.55 (0.0204, 1.78) |

[Full R4 shift table](r4-summary.csv) · [Non-pressure breakdown](non-pressure-summary.csv) · [Individual objective residuals](objective-residuals.csv)

## Parameter movement

Values marked `lower` or `upper` reached their bounds. Changes in P0 standard-error units use the reported P0 conditional standard errors; dashes mark coordinates on a P0 bound or newly released R4 coordinates.

| Parameter | P0 | PAS′ | PAS′w | PAS′-R4 | PAS′-R4 Δ / P0 SE | Endpoint SE | Gradient |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| MEACOO⁻–water kᵢⱼ | -0.16606 | -0.02591 | 0.19225 | -0.32553 | -1.60 | 0.02335 | +6.81e-3 |
| MEAH⁺–water kᵢⱼ at 313.15 K | -0.24595 | -0.5 (lower) | -0.84635 | -0.5 (lower) | -2.37 | — | +1.30e-1 |
| MEACOO⁻–MEAH⁺ kᵢⱼ | -1 (lower) | -1 (lower) | -2 (lower) | -1 (lower) | — | — | +2.01e+1 |
| MEAH⁺–water reciprocal-T slope (K) | 108.62 | 195.29 | 176.67 | 340.47 | +7.11 | 44.10 | +1.02e-4 |
| MEAH⁺ σ (Å) | 5.0109 | 4.5408 | 4.3752 | 4.2959 | -1.16 | 0.05985 | +7.45e-4 |
| **MEACOO⁻ σ (Å)** | 5.2002 | 5.5497 | 5.8 (upper) | 5.8 (upper) | +0.99 | — | -4.04e+1 |
| MEA–water kᵢⱼ | -0.08831 | -0.08815 | -0.08887 | -0.08761 | +0.42 | 0.00102 | -5.45e-3 |
| MEA–water reciprocal-T slope (K) | -5.3829 | -4.4584 | -5.6295 | -3.8293 | +0.66 | 1.774 | -2.43e-3 |
| MEAH⁺ ε/kB (K) | 179.57 | 159.87 | 153.46 | 138.51 | -1.22 | 15.30 | +2.80e-3 |
| **MEACOO⁻ ε/kB (K)** | 203.87 | 216.39 | 454.75 | 209.37 | +0.14 | 8.851 | -1.72e-2 |
| HCO₃⁻–MEAH⁺ kᵢⱼ | 1 (upper) | -1 (lower) | -2 (lower) | 0.40714 | — | 1.114 | +3.24e-4 |
| R4 constant term `a` | 2.151 (fixed) | 2.151 (fixed) | — | -0.849 (lower) | — | — | +5.80e+0 |
| R4 enthalpy shift `δh` (J/mol) | 0 (fixed) | 0 (fixed) | — | 2196.6 | — | 1740.6 | +4.26e-4 |

`MEAH⁺–water kᵢⱼ` varies from `−0.500` at 313.15 K to `−0.721` at 393.15 K (`slope = 340.47 K`). Unlike `PAS′` and `PAS′w`, `HCO₃⁻–MEAH⁺ kᵢⱼ` moves interior (`+0.407 ± 1.114`) rather than to the `−1` bound, and `MEACOO⁻ ε/kB` stays near P0 (`209.37 K` vs `203.87 K`). Because `MEACOO⁻ σ` reaches `5.8 Å` (and `MEACOO⁻–water kᵢⱼ` moves to `−0.3255`), the candidate DEA/AMP donor parameters shift relative to both P0 and PAS′. [All starts' endpoints, bounds, and gradients](parameters.csv)

## Dugas zero-flux pressure and $\alpha = 0.496$ speciation

| T (K) | α | Dugas p* (Pa) | P0 | PAS′ | PAS′w | PAS′-R4 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 313.15 | 0.351 | 77 | 68 (-12.0%) | 82 (+6.6%) | 91 (+17.7%) | 85 (+10.8%) |
| 313.15 | 0.432 | 465 | 274 (-41.1%) | 364 (-21.6%) | 370 (-20.4%) | 350 (-24.7%) |
| 313.15 | 0.496 | 4,216 | 1,474 (-65.0%) | 2,218 (-47.4%) | 1,737 (-58.8%) | 1,797 (-57.4%) |
| 333.15 | 0.351 | 660 | 464 (-29.8%) | 601 (-8.9%) | 645 (-2.3%) | 614 (-7.0%) |
| 333.15 | 0.432 | 3,434 | 1,732 (-49.6%) | 2,430 (-29.2%) | 2,349 (-31.6%) | 2,360 (-31.3%) |
| 333.15 | 0.496 | 16,157 | 7,293 (-54.9%) | 10,907 (-32.5%) | 8,619 (-46.7%) | 9,943 (-38.5%) |

Liquid species at $\alpha = 0.496$ in 7 mol MEA / kg water (mol per mol initial MEA):

| Arm | T (K) | $p_{\mathrm{CO}_2}$ (Pa) | Free MEA | MEAH⁺ | MEACOO⁻ | HCO₃⁻ | Molecular CO₂ |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| P0 | 313.15 | 1,473.6 | 0.07411 | 0.49594 | 0.42994 | 0.06576 | 0.000178 |
| PAS′ | 313.15 | 2,217.8 | 0.06329 | 0.49576 | 0.44095 | 0.05478 | 0.000255 |
| PAS′-R4 | 313.15 | 1,797.1 | 0.07221 | 0.49596 | 0.43183 | 0.06396 | 0.000128 |
| P0 | 333.15 | 7,293.1 | 0.09124 | 0.49544 | 0.41332 | 0.08199 | 0.000625 |
| PAS′ | 333.15 | 10,907.3 | 0.07906 | 0.49515 | 0.42580 | 0.06933 | 0.000864 |
| PAS′-R4 | 333.15 | 9,943.3 | 0.08475 | 0.49554 | 0.41971 | 0.07575 | 0.000499 |

[Exact Dugas predictions](dugas.csv) · [Dugas speciation](dugas-speciation.csv)

## Starts and numerical checks

All three starts converged within the relative cost-change tolerance (`10⁻¹⁰`), passed full objective replay with zero equilibrium refusals, and reached the same basin (`cost` spread `< 8 × 10⁻¹⁰`, max parameter spread `0.16 J/mol` in `δh` and `0.0055 K` in `MEAH⁺–water` slope, max pressure AARD difference `0.00037` percentage points). As in prior #450 prototypes, endpoint optimizer projected gradients (`1.57–1.81 × 10⁻⁴`) exceed the separate gradient tolerance (`10⁻⁸`, `stationarity_met = False`). The cross-prototype stationarity review found the 10⁻⁸ gradient miss immaterial at reporting precision. All starts met the 10⁻¹⁰ relative cost-change tolerance, the maximum interior |gᵢ| SEᵢ was 5.8 × 10⁻⁴ objective units, the largest multi-start pressure AARD spread was 0.0013 percentage points, and all active-bound KKT signs were satisfied. Exact stationarity and global optimality remain unverified.

| PAS′-R4 start | Initial objective | Replayed objective | Iterations | Solver stop | Replay | Fit time (s) |
| --- | ---: | ---: | ---: | --- | --- | ---: |
| PAS′ endpoint | 237.68977034 | 218.60612072 | 19 | converged | pass | 54.7 |
| E (reported) | 321.04777308 | 218.60612072 | 29 | converged | pass | 70.2 |
| R4-shifted | 767.84251958 | 218.60612072 | 37 | converged | pass | 93.8 |

All 1,251 fitted-row replays and 1,212 pressure scores across the three starts and two loading conventions met their equilibrium tolerances (`Available`, `requested_tolerance_met = True`). Independent verification (`verify.py`) confirmed start vectors, objective sums, R4 algebraic identities, pressure summaries, non-pressure breakdowns, and Dugas speciation mass/charge balances, and `python -m analyses.amines.displays --check` exited `0`. This is a prototype only; reported results and the manuscript remain unchanged. [Start diagnostics](starts.csv)
