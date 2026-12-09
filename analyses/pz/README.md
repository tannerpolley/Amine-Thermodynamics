# Piperazine Stage 1

[Issue #454](https://github.com/tannerpolley/Amine-Thermodynamics/issues/454)
tests whether an aqueous PZ correlation can carry forward to a concentrated
PZ solid boundary and later blend work. Calibration uses Hilliard (2008)
Appendix D.5 CO₂ partial pressure (62 rows) and the Ermatchkov et al. (2003)
monocarbamate and dicarbamate NMR groups (121 and 111 rows). The NMR
denominator is analytical PZ. The measured NMR solvent is D₂O, represented as
H₂O under the adopted A12 convention. The fit uses the original measurement
covariance. Water, CO₂, inorganic-ion parameters and R1–R3 stay fixed to the
reported Paper 1 MDEA endpoint.

## Historical replay and calibration arms

A12's historical vapor included HPZCOO. The counterfactual replay changes
only that support to H₂O, CO₂ and PZ. Across 294 archived states, the change
leaves all NMR predictions identical and changes pressure by at most
4.63 × 10⁻⁹ Pa. The two A12 replays keep the exact archived parameter vector,
including its original fixed Born diameters. The Stage 1 charts use the
accepted diameter ties. The primary chart fixes PZH⁺–HCO₃⁻ \(k_{ij}\) at
zero, the 12-coordinate control estimates it, and the piperidine arm ties
PZ and HPZCOO to the low-permittivity proxy. Each arm has A12 and neutral
starts. The conditional errors use the calibration Jacobian in physical
coordinates with any active box bounds fixed.

The December 2 initial fits and phase census results were recovered from
`archive/454-pz-stage1`. The archived penalty campaigns each admitted two
stability cuts at the Kamps row 68 stock, with pressure determined by the
model. The pressure residuals in the objective came from Hilliard. The follow-up
keeps only synthetic grid and calibration parents eligible for new
penalties. The independent path starts at the unpenalized calibration
endpoint. A continuation initialized from December's penalized point
retains its earlier contact with the Kamps conditions. Results from both
paths carry that provenance.

| Endpoint | Hilliard D.5 AARD (%) | Calibration cost | NMR RMSE, mono / di | Total / liquid descents | Deepest TPD/RT, any / liquid | 10 m liquidus at 0.325 (°C) |
| --- | ---: | ---: | --- | --- | --- | ---: |
| Historical A12 | 19.16 | 20,698.62 | 0.03767 / 0.02834 | 874 / 738 | −0.59653 / −0.59653 | 20.37 |
| A12, liquid-only HPZCOO | 19.16 | 20,698.62 | 0.03767 / 0.02834 | 873 / 737 | −0.59653 / −0.59653 | 20.37 |
| 11-coordinate primary, round 4 | 20.72 | 20,167.60 | 0.03734 / 0.02899 | 5 / 3 | −0.15018 / −0.003026 | 14.17 |
| 12-coordinate control | 19.77 | 20,778.46 | 0.03649 / 0.02907 | 218 / 215 | −0.51594 / −0.51594 | 10.65 |
| Piperidine proxy, round 2 | 20.22 | 20,336.80 | 0.03632 / 0.02895 | 13 / 11 | −0.16217 / −0.01714 | 14.91 |
| Targeted stability anchor | 28.43 | 26,956.79 | 0.04202 / 0.03051 | 0 / 0 | — | 16.16 |

The A12 rows report the default census. At 333.15 K, loading 1.00
mol CO₂/mol PZ, and three times bubble pressure, the corrected default
search missed one original liquid witness. Its original composition
and packing give the same −0.005377 TPD/RT when evaluated directly
at the corrected parent. Including that witness recovers the original
874 total and 738 liquid descents.
[Cross-configuration witness replay](results/historical-a12/cross-seeded-witnesses.json.gz)

The free PZH⁺–HCO₃⁻ \(k_{ij}\) in the 12-coordinate control was −0.351
with conditional SE 1.54. The primary and piperidine charts fixed that
pair. Round 4's conditional SE for HPZCOO \(u/k_B\) was 10.2 K and the
piperidine arm's was 8.68 K. The PZH⁺–water interaction was at its
lower bound in both penalized fits. Calibration-only replay of each
listed refit reproduced its 294 predictions bit-for-bit on a second
solve. The largest relative difference from the retained optimizer
prediction was 3.49 × 10⁻¹³ and the largest scaled equilibrium residual
was 1.09 × 10⁻¹².

The two primary unpenalized starts differed in cost by 4.65 × 10⁻⁶.
The piperidine starts differed by 9.41 × 10⁻⁵. The neutral start in the
12-coordinate chart reached its iteration limit at 20,818.10. The
continued A12 start converged at 20,778.46. The pressure and NMR error
columns are unweighted. Calibration cost uses the original combined
measurement covariance.

The original A12 liquidus entries use its original shared coefficients.
The comparable A12 baseline with the Paper 1 shared coefficients turns
upward through 20 °C at loading 0.31889 and reaches 21.15 °C at 0.325.
The round-4 curve decreases at all 17 sampled 10 m loadings and crosses
20 °C at 0.26854. Its 14.17 °C at 0.325 remains above Freeman's visual
reference near 0 °C around 0.33.

## Numerical methods

The census covers 3,564 stock-grid parents and 329 additional distinct
measured parents. The temperature-sorted workers evaluate 305 grouped
witnesses first, then evaluate all applicable distinct archived witnesses
when the coarse minimum is below +0.01 TPD/RT, a native descent or near
threshold trial appears, or the first tier is incomplete. Both bank
tiers respect the selected vapor support. A complete finite census has
the stated search coverage. Global stability lies beyond that coverage.

Each new penalty round refreshes up to 20 deepest liquid witnesses at
their actual grid or calibration parent. The cut pool holds at most
64 states. Fits run in isolated processes under a 1 GiB aggregate RSS
guard. A matched trace-species face is retained with the original and
reduced TPD minima. Census exceptions retain the signed depth, the
analytical stock, loading, temperature, pressure and reason where the
solver could not complete.

## Reopened phase frontier

The fourth primary penalty round used the original December cut lineage,
refreshed the current witnesses and tightened the penalty scale from 0.003
to 0.001. The full census found 3,888 passes and five resolved descents.
Three were liquid-side, down from nine in round 3. Their deepest TPD/RT
was −0.003026, compared with −0.017753 in round 3. The 20,168 calibration
cost was 0.31% higher than in round 3.

The three liquid descents are all at 313.15 K for the same 5.07 mol PZ
per kg water stock. At loading 1.64226 mol CO₂/mol PZ both compression
levels descend, with TPD/RT of −0.001280 at 1.252 MPa and −0.003026 at
3.577 MPa. The trial liquid is enriched in molecular CO₂ (0.345–0.372
mole fraction) and HPZCOO (0.200–0.204). At loading 1.60, the descent
at 3.378 MPa is −0.0003581. This witness instead contains 0.243 mole
fraction HCO₃⁻ and 0.107 PZH₂²⁺. The two remaining descents are
vapor-side at 333.15 K and fixed 100 kPa in Ermatchkov Table 4 rows 1
and 16, at −0.15018 and −0.07376 TPD/RT. [Round 4 census](results/reported/search-extension-4.json.gz)

Ermatchkov's 0.1 MPa refers to the volumetric CO₂ charging calculation
near 293 K. The evacuated NMR tubes were sealed after filling and
thermostatted before measurement. The round-4 vapor descents answer
the imposed 100 kPa census question. The experimental equilibrium
pressure in those sealed tubes is unreported. [Ermatchkov et al., §2, p. 1278](https://doi.org/10.1016/S0021-9614(03)00076-4)

The modeled bubble pressures for the two Table 4 rows are 116.32 and
107.70 kPa. Their vapor-like witness packing fractions are approximately
0.00044, compared with 0.459–0.461 for the parent liquids. The three
rich-stock liquid witnesses have packing fractions of 0.443–0.467
and native stationary residuals no larger than 4.10 × 10⁻¹².
[Detailed phase replay](results/reported/diagnose-extension-4.json.gz)
Projecting the two low-density witness compositions onto H₂O, CO₂ and
PZ alone and evaluating them at the original parent gives TPD/RT of
−0.15013 and −0.07375.

An HPZCOO diameter reduction of 0.104 Å and a dispersion-energy reduction
of 7.32 K removed the local dense-liquid descents. The same probe with a
−0.25 change in the P4 log-law offset also cleared the fixed-pressure
vapor witnesses. The resulting point passed all 3,893 parents, including
1,988 full-bank fallbacks. Its PZH⁺–water interaction remains at the lower
bound. This demonstrates a zero-descent point within the bounded chart
for the declared finite search. The calibration cost is 33.7% higher
than round 4. [Local probes](results/reported/anchor-probes-extension-4.json.gz) · [Anchor census](results/reported/search-anchor-extension-4.json.gz)

The first hold-out-isolated penalty attempt used 20 grid cuts. Each
replayed its admitted minimum. One lost the stability measure late in
the optimizer at 323.15 K, loading 1.40, and 1.05 times bubble pressure.
The native trial residual at the final available iterate was
1.87 × 10⁻¹⁴, but the trial was indeterminate and the combined fit
returned no parameter vector. Its archived witness contains
8.34 × 10⁻¹¹ mole fraction hydroxide. The trace-face probe tests whether
removing that species preserves the signed TPD at admission and at the
refused iterate. The face reproduces the latter signed TPD within
2.1 × 10⁻¹⁰ and retains the same indeterminate finite-split result. At
that iterate the raw TPD/RT is −1.388 × 10⁻⁴ with an estimated TPD error
of 1.92 × 10⁻⁸. The stationary and parent pressure residuals are
below their requested tolerance. The remaining refusal is in the
finite-split evidence, after stationarity.
[Independent fit results](results/reported/grid-only-1/fit.json.gz) · [Trace-face probe](results/reported/grid-only-1/trace-repair.json.gz)

The loaded SLE diagnostic estimates an \(a+b/T\) hexahydrate law from
24 unloaded Fosbøl et al. (2011) Table 1 rows for each liquid model.
The 10 mol/kg water curves hold all analytical CO₂ in the reacting
liquid at 100 kPa and use mol CO₂ per mol alkalinity. They test the
lean-side PZ·6H₂O boundary against the trend in [Freeman et al., Fig. 1](https://doi.org/10.1016/j.ijggc.2009.10.008).
The historical replay also retains the comparison after restoring the
Paper 1 shared coefficients used in the Fosbøl benchmark.

## Wave 2 disposition

The 11-coordinate round-4 fit has the fewest descents among the
penalized fits tested on the full grid, with three liquid and two
vapor descents. The targeted
zero-descent anchor provides a numerical feasibility reference. It
inherits the December Kamps-condition cut lineage, and the independent
fit stopped at the finite-split refusal. The
[parameter record](results/wave2-candidate.json) carries the anchor
and records its Wave 2 eligibility as false. PZ solids, CESAR1 and
MDEA + PZ remain gated on a qualifying endpoint.

## Reproduction

Use the immutable ePC-SAFT 0.1.2 wheel from `38fba6d4`, verified against
`uv.lock`. The Stage 1 runner uses the repo checkout and three workers.

```sh
export AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
agent-heavy uv run --no-sync python -m analyses.pz.run historical-census
agent-heavy uv run --no-sync python -m analyses.pz.run diagnose --arm reported --label extension-4 --anchor
agent-heavy uv run --no-sync python -m analyses.pz.run extend --arm reported --from-unpenalized --through 1
agent-heavy uv run --no-sync python -m analyses.pz.run compare
```

The [December results](results/README.md) give the held-out campaign
inventory, source provenance and original phase search accounting.
[Comparison and replay](results/stage1-comparison.json) ·
[Multi-start fits](results/stage1-multistart.csv) ·
[Conditional standard errors](results/stage1-conditional-se.csv) ·
[Census exceptions](results/stage1-census-exceptions.csv)
