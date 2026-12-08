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

The December 2 initial fits and phase receipts were recovered from
`archive/454-pz-stage1`. The archived penalty campaigns each admitted two
stability cuts at the Kamps row 68 stock, with pressure determined by the
model. The measured pressure never entered the objective. The follow-up
keeps only synthetic grid and calibration parents eligible for new
penalties. The independent path starts at the unpenalized calibration
endpoint. A continuation initialized from December's penalized point
retains its earlier contact with the Kamps conditions. Results from both
paths carry that provenance.

## Numerical methods

The census covers 3,564 stock-grid parents and 329 additional distinct
measured parents. The temperature-sorted workers evaluate 305 grouped
witnesses first, then evaluate all applicable distinct archived witnesses
when the coarse minimum is below +0.01 TPD/RT, a native descent or near
threshold trial appears, or the first tier is incomplete. Both bank
tiers respect the selected vapor support. A complete finite census has
the stated search coverage and does not certify global stability.

Each new penalty round refreshes up to 20 deepest liquid witnesses at
their actual grid or calibration parent. The cut pool holds at most
64 states. Fits run in isolated processes under a 1 GiB aggregate RSS
guard. A matched trace-species face is retained with the original and
reduced TPD minima. Census exceptions retain the signed depth, the
analytical stock, loading, temperature, pressure and reason where the
solver could not complete.

The loaded SLE diagnostic estimates an \(a+b/T\) hexahydrate law from
24 unloaded Fosbøl et al. (2011) Table 1 rows for each liquid model.
The 10 mol/kg water curves hold all analytical CO₂ in the reacting
liquid at 100 kPa and use mol CO₂ per mol alkalinity. They test the
lean-side PZ·6H₂O boundary against the trend in [Freeman et al., Fig. 1](https://doi.org/10.1016/j.ijggc.2009.10.008).
The historical replay also retains the comparison after restoring the
Paper 1 shared coefficients used in the Fosbøl benchmark.

## Reproduction

Use the immutable ePC-SAFT 0.1.2 wheel from `38fba6d4`, verified against
`uv.lock`. The Stage 1 runner uses the repo checkout and three workers.

```sh
export AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
agent-heavy uv run --no-sync python -m analyses.pz.run historical-census
agent-heavy uv run --no-sync python -m analyses.pz.run extend --arm reported --from-unpenalized
agent-heavy uv run --no-sync python -m analyses.pz.run compare
```

The [December results](results/README.md) give the held-out campaign
inventory, source provenance and original phase search accounting.
