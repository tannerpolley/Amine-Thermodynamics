# Conditional nonlinear uncertainty for the flagship fits

The MEA P0 fits put MEAH⁺–HCO₃⁻ at +1 and MEAH⁺–MEACOO⁻ at −1 in **all 32 draws**. Fixing those interactions at zero and refitting the other ten coordinates raises twice the weighted cost difference by 1.87 and 9.71, respectively. Repeated contact with a limit supplies no evidence that the corresponding unconstrained parameter is known exactly. The temperature law, fixed donors, data selection, chemistry, bounds and stability cuts all condition these results.

## Sampling and response

All 256 joint refits returned usable endpoints under the native optimizer stopping rules. None met the separate projected-gradient stationarity criterion. The largest projected-gradient infinity norm was 0.00190 (MDEA). The table gives the central 68% empirical ranges (16th and 84th percentiles, linear interpolation). These are descriptive sensitivities to block weights. Single-source series cannot establish between-laboratory variation. The apparent precision excludes uncertainty in the fixed donors, measurement scales, model discrepancy and selection of the fitted chart.

| Chart | Lean pCO₂, kPa | Rich pCO₂, kPa | −ΔH at lean loading, kJ/mol CO₂ |
|---|---:|---:|---:|
| MEA P0 | 0.00925–0.0100 | 0.138–0.154 | 82.66–82.88 |
| DEA | 0.399–0.437 | 3.95–4.21 | 64.51–65.41 |
| MDEA | 2.92–3.73 | 11.7–14.5 | 46.73–49.09 |
| AMP | 0.337–0.455 | 2.16–2.50 | 56.27–60.84 |
| PAS′ | 0.00997–0.0112 | 0.182–0.193 | 85.74–86.43 |
| PAS′-SO | 0.0102–0.0112 | 0.183–0.199 | 85.08–85.76 |
| MEA+MDEA | 0.149–0.213 | 6.11–6.69 | 76.19–78.29 |
| CESAR1 C4-heat | 0.0243–0.0268 | 0.338–0.457 | 96.64–100.09 |

States use 313.15 K and 0.2 / 0.4 mol CO₂ per mol amine. The unloaded solutions contain 30 wt% single amine, 15 + 35 wt% MEA + MDEA or 26.6 + 12.8 wt% AMP + PZ. Differential heat uses the native convention of each study. C4-heat reports positive −ΔH at bubble pressure by the isobaric fugacity derivative. Other charts store signed ΔH at the larger of 1 bar and 1.05 times bubble pressure. These values describe the computed liquid branch. They provide no new global phase-stability test.

The paired PCG64 stream (seed 484) assigns one independent Exp(1) weight to each block, shared across charts wherever the ID is shared. Multipliers preserve the original weighted mass of each (group, kind) stratum. Singleton strata have multiplier one. The calibration scales, covariance blocks, ties and reaction pivots stay intact. Full and half-sample results show Monte Carlo sensitivity. For example, the PAS′ bicarbonate upper percentile moved by +0.673 from 16 to 32 draws. It reached −1 in 20 draws and +1 in two. The PAS′-SO carbamate pair and CO₂–carbamate interaction each reached their lower bound in 29 draws. AMP carbamate diameter and hydrolysis enthalpy increment hit their lower limits in 32 and 25 draws.

P0 diameter–energy correlations were −0.948 for MEAH⁺ and −0.799 for carbamate. The corresponding PAS′-SO values were −0.804 and −0.553. Its two ion pairs gave −0.338. A constant coordinate has undefined correlation (JSON null). The two MEA+MDEA ion pairs gave −0.951. C4-heat A–PC ranged from 0.125 to 0.459 around a median of 0.223, with a +0.041 change in median from 16 to 32 draws.

## Reference and profiles

The archived estimates and predictions remain the reporting basis. Continued optima define ΔC = 0, including PAS′-SO, MEA+MDEA and C4-heat. For C4-heat the objective changed by −2.52 × 10⁻¹⁰. Two two-decimal rounding boundaries changed. Hartono_CESAR_P bias moved from −23.03508 to −23.03484% and Bruder_CO2 AARD from 36.86492 to 36.86522%. The unrounded shifts were +0.00023778919111450136 and +0.00029919848735460164 percentage points, respectively. All five printed coefficients, three total duties and printed solid-onset metrics were unchanged.

Bound profiles move inward by 1, 5, 20 and 50% of the feasible span. Interior profiles start at half and one bootstrap SD, then expand to cover the draw spread or a bound. The PZ profiles use the native coordinate scales and bracket the leave-series-out spread. Salt profiles span the bounds and solid profiles use the retained conditional standard errors as step sizes. Every point refits all nuisance coordinates. Refined points and alternate starts remain in the profiles. The minimum converged cost at each pin defines the sampled curve. A monotone rise describes only the evaluated grid. No universal χ² threshold or confidence level applies to these weighted objectives.

The PAS′ bicarbonate profile has competing minima. At zero, twice the cost increase was 0.948 from the neighboring fit and 232 from the alternate start. The analogous AMP hydrolysis profile rose only 0.509 by the time the increment moved from −5 to 0 kJ/mol. The sodium and carbonate intercepts rose much more steeply in their own objectives, reaching 9841 and 1789 at zero. Cost magnitudes across charts use different scales.

## Deterministic sensitivities

PZ uses Round 4 extension-4, with 20167.603 data cost and 5.461 penalty cost across 36 fixed cuts. Option A retains profiles and whole-series deletions because the Wave 1 Round 3 penalty fit stalled during bootstrap. The pilot took 1315.5 s for one draw and exhausted 100 iterations at projected gradient infinity norm 1.826. The 24 PZ deletions retain the covariance submatrix for the remaining complete blocks. The resulting parameter movements are sensitivity measures conditional on the cuts.

The sodium cascade keeps its original linear temperature laws and each stage's earlier donors fixed. Deleting its only NaCl isotherm leaves zero observations for one coordinate. Bicarbonate and carbonate each have five temperature deletions. The carbonate slope ranges from −0.0200 to 0.0192 K⁻¹ under deletion. The three two-coefficient solid laws keep the Round 4 liquid and ice law fixed. Deleting one stock at a time gives full-table onset MAE ranges of 1.32–1.43 K for PZ·6H₂O (24 stocks), 1.57–2.16 K for PZ·½H₂O (6) and 2.03–2.63 K for anhydrous PZ (5). These are sensitivity checks on the original table.

## Numerical qualifications

Across 48 profile axes, 356 of 401 noncentral attempts contributed usable points, including all 45 salt attempts and 75 of 118 PZ attempts. The seven alternate starts at bicarbonate and carbonate grid endpoints reproduced the neighboring fits’ costs. All non-PZ grids rose on each sampled side. Two MEA alternate starts failed, and the retained LHS-21 start recovered both endpoints. Of 21 PZ sides, 13 rose across the full grid. Eight remain unresolved, covering the lower piperazinium diameter, upper piperazinium energy, both carbamate diameter directions, both P3 offsets, lower P4 offset and upper P5 offset. For the one-sided PZH⁺–water profile, 2ΔC rose from 2.70 to 24.87, 74.65 and 3140.53 as the interaction moved from −1 to −0.985, −0.925, −0.70 and −0.25.

The 43 excluded PZ attempts include 33 with no endpoint, four iteration stops, five unusable endpoints after optimizer termination and one liquid-minimum switch. The five unusable endpoints had projected-gradient infinity norms from 17.8 to 30.0. Their final rejected trials at observation 318 had equilibrium residuals of 6.22–9.65 × 10⁻¹⁰ against a 10⁻¹⁰ target. The resulting small steps or cost changes did not establish stationarity.

A smaller numerical cost appeared on the PZ carbamate diameter profile at 7.40479 Å. Its data and penalty terms were 20150.160 and 12.129, giving 2ΔC = −21.55. Independent replay reproduced this point. Moving 10⁻⁷ in the scaled nuisance descent direction switched the fourth liquid stability cut to a different composition. Direct evaluation of that composition at the original pinned point gave TPD/RT = −0.008394 instead of −0.000432, increasing the penalty by 35.13. At the reference point the same supplied trial was shallower than the native minimum. This accounts for the apparent improvement. The raw profile retains the point and its diagnostic, excludes it from the envelope and leaves that side unresolved. The fixed cuts and the reported endpoint are unchanged.

The native function tolerance can be met while projected gradients remain large, especially where a PZ liquid trial changes branch. The ledger preserves these diagnostics. Failed starts do not establish physical infeasibility. Initial or final equilibrium refusals retain the Engine reason. Midpoint refinement and alternate retained starts test whether a neighboring optimum is accessible without changing the cuts. The 100-iteration PZ stops retain the scaled gradient, singular values, objective history near the stop and any rejected equilibrium trials.

Three MDEA and two AMP draws needed the native replay-gated continuation. Their scaled Jacobian condition numbers were about 5100–5700 and 950–1100, respectively. For PAS′-SO draw 22 (zero-based), a bound nudge at the optimizer origin produced an initial step of only 2.33 × 10⁻¹⁰ in scaled coordinates. The solver stopped on cost change with projected gradient 4.99. Translating the coordinates to a nonzero origin at the same physical start reduced cost from 217.545 to 213.443 and projected gradient to 2.71 × 10⁻⁵. Both attempts are recorded.

## Reading and reproducing the packet

Each owner's census orders its native physical coordinates and lists ties, units, bounds and observation blocks. Lowercase pz denotes aqueous PZ and uppercase PZ denotes the anhydrous solid. Profile and deletion vectors follow the census. For enthalpy shifts the summary adds the archived increment to the native displacement. The profile reporting offset gives the same conversion for a pin. The attempt ledger links each owner's profile and deletion records and retains every bootstrap endpoint, including intermediate stops. Solver convergence, projected gradient and stationarity are separate fields. A refusal has its start and diagnostic in place of a fabricated optimum.

Run the analyses.amines.flagship_uq module under agent-heavy with AGENT_HEAVY_CORES=6 and OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and MKL_NUM_THREADS each set to 1. Run --preflight OWNER for each census owner in a separate process and inspect any printed changes before --campaign. Use --report to collect the checkpoints under .pse-runs/flagship-uq. Start new calculations with a fresh scratch directory when inputs change.
