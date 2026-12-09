# Paper 2 non-PZ binary blends

This study calculates equilibrium stripper duties and maps sampled fluid phase
stability for MEA + MDEA, DEA + MDEA, and MEA + AMP. It uses the frozen
Paper 1 single-amine parameters on ePC-SAFT 0.1.2 and the retained blend
coefficients from [#461](https://github.com/tannerpolley/Amine-Thermodynamics/issues/461)
and [#463](https://github.com/tannerpolley/Amine-Thermodynamics/issues/463).
The promoted MEA + MDEA arm uses the three fitted dispersion pairs with an
empty physical CO₂ overlay. DEA + MDEA uses the zero-fit blend. MEA + AMP
uses zero cross coefficients and compares the coefficient fitted at 15/15 wt%.
The MEA + MDEA single-pair transfer is the historical comparison.

## Results

The three-pair MEA + MDEA fit lowers Austgen AARD from 76.49% to 24.15%
and clears the 110 °C rich-top descent. Its 40 °C absorber-rich liquid at
100 kPa and loading 0.345792 has a dense descent of −0.0003532 in TPD/RT.
All three duties for that arm are conditional on a homogeneous absorber.
The transfer calculation has dense descents at both its 110 °C rich top
and the 348.15 K exchanger midpoint used by that same duty. The
calculated rich loading drops from 0.527575 on the transfer arm to
0.345792 on the three-pair arm. At 110 °C their capacities are 2.077 and
1.158 mol CO₂ per kg unloaded solvent. Changing from transfer to three
pairs changes desorption by −0.321, sensible by +0.302 and vaporization
by +0.189 GJ/t CO₂. The comparison changes the fitted interactions and
the calculated process states together.

| Unloaded stock and arm | 110 °C | 120 °C | 130 °C |
| --- | ---: | ---: | ---: |
| MEA + MDEA 15/35, three-pair | 2.596† | 2.487† | 2.399† |
| MEA + MDEA 15/35, transfer | 2.425† | 1.704 | 1.653 |
| DEA + MDEA 15/35, zero-fit | 2.686 | 2.586 | 2.490 |
| MEA + AMP 15/15, zero-fit | 2.766 | 2.646 | 2.553 |
| MEA + AMP 9/21, zero-fit | 2.724 | 2.616 | 2.529 |
| MEA + AMP 21/9, zero-fit | 2.790 | 2.659 | 2.562 |
| MEA + AMP 15/15, fitted | 2.841 | 2.710 | 2.610 |
| MEA + AMP 9/21, fitted at 15/15 | 2.785 | 2.671 | 2.579 |
| MEA + AMP 21/9, fitted at 15/15 | 2.855 | 2.712 | 2.607 |

Total duties are GJ/t CO₂. † marks a resolved TPD descent on a duty
state. [Duty components, capacities and phase status](stripper_duties.csv)

All 27 duties and 184 experimental-coordinate predictions returned
numerical results. The maximum absolute absorber and lean CO₂ pressure
target errors were 0.000026 and 0.000441 Pa. The maximum
bubble and compressed liquid parent row residuals were
$1.15\times10^{-12}$ and $1.91\times10^{-12}$, respectively, against
the inherited solver row tolerance of $10^{-10}$.

### Sampled phase limits

All 2,533 searches completed with zero unresolved trials. There were 554
resolved trials across 130 parents. Every resolved trial was liquid, with
packing fractions from 0.411 to 0.460. Grid and experiment counts treat
each pressure factor as a separate parent. The absorber is counted once
per composition and arm and applies to all three temperatures.

| Blend and arm | Grid D/A/N | Experiment D/A/N | Duty D/A/N | Most negative TPD/RT |
| --- | ---: | ---: | ---: | ---: |
| MEA + MDEA, three-pair | 105/256/256 | 8/32/32 | 1/13/13 | −0.19017 |
| MEA + MDEA, transfer | — | 6/32/32 | 2/13/13 | −0.03282 |
| DEA + MDEA, zero-fit | 0/256/256 | 0/32/32 | 0/13/13 | — |
| MEA + AMP, zero-fit | 0/768/768 | 0/136/136 | 0/39/39 | — |
| MEA + AMP, fitted | 8/768/768 | 0/136/136 | 0/39/39 | −0.00514 |

D/A/N is parents with descents / fully available searches / requested parents.
The grid descent regions below list inclusive sampled loadings in increments
of 0.05 mol CO₂/mol amine. [Exact temperatures and each pressure-factor
search](tpd_grid.csv.gz) · [Every descent and competing liquid composition](tpd_descents.csv)

| Blend and stock | Temperature (K) | 1.05× bubble pressure | 3× bubble pressure |
| --- | ---: | ---: | ---: |
| MEA + MDEA three-pair, 15/35 | 313.150 | 0.35–0.80 | 0.35–0.80 |
| | 326.007 | 0.40–0.80 | 0.40–0.80 |
| | 338.864 | 0.40–0.80 | 0.40–0.80 |
| | 351.721 | 0.45–0.80 | 0.45–0.80 |
| | 364.579 | 0.45–0.80 | 0.45–0.80 |
| | 377.436 | 0.55–0.80 | 0.55–0.80 |
| | 390.293 | 0.75–0.80 | 0.70–0.80 |
| MEA + AMP fitted, 15/15 and 21/9 | 313.150 | 0.75 and 0.80 | 0.75 and 0.80 |

The deepest grid descent is −0.19017 at 313.15 K, loading 0.80 and
1.05× bubble pressure on the promoted MEA + MDEA stock. The fitted
MEA + AMP minimum is −0.00514 at 313.15 K, loading 0.80 and 3× bubble
pressure on the 15/15 stock. Neither blend descends at any tested grid
loading at 403.15 K. The only experimental descents are in Austgen
Table III at 313.15 K. The three-pair arm descends at loadings 0.5975,
0.649, 0.718 and 0.779, and the transfer arm at 0.356, 0.718 and 0.779,
in each case at both pressure factors.

| Duty descent | Temperature (K) | Loading | Parent pressure (kPa) | TPD/RT |
| --- | ---: | ---: | ---: | ---: |
| Three-pair, absorber rich | 313.15 | 0.345792 | 100.000 | −0.0003532 |
| Transfer, 110 °C rich top | 383.15 | 0.527575 | 1,494.350 | −0.0042577 |
| Transfer, 110 °C exchanger midpoint | 348.15 | 0.334967 | 100.000 | −0.0041215 |

### VLE and conditional uncertainty

The zero-fit DEA + MDEA model gives 17.96% AARD and −17.11% bias on
Austgen Table IV. At the 15/15 wt% Choi calibration stock, the fitted
MEA + AMP comparison reduces log₁₀ pressure RMSE from 0.470 to 0.463
and raises AARD from 41.25% to 55.85%. At 21/9, the 0.025 kPa row drives
zero-fit and fitted AARDs of 104.95% and 114.67% across 23 points.
The 22-point sensitivity gives 25.14% and 31.08%, respectively.
[AARD, signed bias and both RMSEs](vle_metrics.csv)

| Fitted pair | Coefficient | Conditional SE |
| --- | ---: | ---: |
| MEA carbamate–MDEAH⁺ | −0.64834 | 0.05937 |
| Bicarbonate–MDEAH⁺ | −0.76305 | 0.13028 |
| Neutral MEA–MDEA | −0.02478 | 0.01751 |
| MEA carbamate–AMPH⁺ | +0.75531 | 1.05127 |

The MEA + AMP coefficient has an SE larger than its fitted magnitude.
Its local sensitivity provides weak support for a well-determined
blend parameter. [Full conditional covariance and correlations](packet_nonpz_blends.json)

## Methods

- **Duty.** Call the [#464 screen](../../amines/results/prototype/epcsaft-high-t-caloric-reaction-unlock/study.py)
  for each arm and stock. The CO₂ pressure targets are 5 kPa at 313.15 K
  for the absorber and 10 kPa at 383.15, 393.15, or 403.15 K for the lean
  solvent. Use a 1 kg unloaded stock with water as the balance and loading
  in mol CO₂ per mol total analytical amine. The desorption term uses the
  difference in equilibrated lean and rich liquid enthalpies at the hot
  rich-top pressure after compression, plus pure CO₂ vapor enthalpy. The
  vaporization term is the hot rich bubble water/CO₂ vapor ratio times
  pure-water latent heat. The sensible term uses equilibrated heat capacity
  at the mean rich/lean loading and mean absorber/stripper temperature
  with a 10 K cross-exchanger approach. All three are in GJ per tonne CO₂
  released. The model uses the #464 water ideal-gas heat capacity through
  500 K, the retained AMP [Joback record](../../amines/results/prototype/amp-stripper-extension/ideal-gas-cp.json),
  and the original reaction coefficients with upper bounds extended to at
  least 423.15 K. The ledger marks extrapolation beyond the previous
  reaction intervals and retains Engine parameter-domain warnings.
- **Stability.** Use eight evenly spaced temperatures from 313.15 to
  403.15 K, a 90/7 K increment, and loadings from 0.05 to 0.80 by 0.05.
  Grid stocks are 15/35 wt% for the two MDEA blends and 15/15, 9/21 and
  21/9 wt% for each MEA + AMP arm. The grid includes both 1.05 and 3.0
  times the calculated total bubble pressure at every state. The pressure
  factors also apply to every experimental composition and loading.
  The duty census covers the absorber-rich liquid and the three lean
  exits and hot rich-top liquids, using max(100 kPa, 1.05 times bubble
  pressure) as in #464. The hot rich top supplies the steam flash
  vapor composition. Its compressed liquid is also the rich enthalpy
  state. For each stripping temperature the census adds the lean
  liquid at that same reboiler pressure and the exchanger midpoint
  at its caloric pressure. The historical transfer comparison is
  screened at its experimental and duty coordinates.
- **VLE.** Experimental-coordinate tests use CO₂ partial pressure.
  Austgen Tables III and IV supply 16 rows each from the average of
  the two liquid-sample loadings. Each model supplies the water content
  of the nominal unloaded 2 M + 2 M stock at 298.15 K and 101.325 kPa,
  following #463. The Engine flags the 298.15 K stock calculation
  below the 313.15 K MEA working-parameter interval. Choi Table 3
  supplies 68 rows across 9/21, 15/15 and
  21/9 wt% MEA/AMP. The 21/9 sensitivity omits the printed 0.025 kPa
  observation at 373.15 K and loading 0.095 in the sensitivity metrics
  only. All 68 rows remain in the pressure and phase ledgers. The source
  locators were checked against Zotero attachments UNTA6KIT
  (Austgen, Tables III–IV and p. 550) and Q3FE7CT8 (Choi, Table 3,
  PDF p. 6). Their SHA-256 hashes match the two predecessor source receipts.
  [Austgen et al. (1991)](https://doi.org/10.1021/ie00051a016) ·
  [Choi et al. (2020)](https://doi.org/10.1021/acsomega.0c04046)
- **Uncertainty.** The local conditional covariance is
  $s^2 (J^\mathsf{T} J)^{-1}$, evaluated by SVD with
  $s^2=\sum_i \ln^2(P_{\text{calc},i}/P_{\text{obs},i})/(n-p)$.
  $J$ is a centered finite difference of the natural-log pressure residual,
  including the arm-specific Austgen stock conversion. The packet reports
  the covariance, correlation, singular values, and change in the standard
  errors when halving the step. Conditional SEs hold all Paper 1 parameters
  and observation coordinates fixed and use the unweighted calibration
  objective. An SE measures local curvature under these assumptions.
  Global identifiability and propagation to equipment duty require
  different analyses.

A resolved TPD descent is a lower-Gibbs fluid direction for the specified
compressed liquid. The counts refer to distinct search parents. The descent
ledger retains each competing trial individually, with phase kind, packing
fraction and species mole fractions. A completed search without a witness
applies to the finite native trial set. A numerical duty with a descent
at a consumed homogeneous liquid state is conditional. The protocol
does not model equipment, hydraulic margins, or solid phases.

## Retained data and replay

- [Wave 2 packet](packet_nonpz_blends.json) contains models, duties, VLE metrics,
  conditional SEs, and TPD counts (individual descent parents live in
  [tpd_grid.csv.gz](tpd_grid.csv.gz) and [tpd_descents.csv](tpd_descents.csv)).
- [Summary](summary.json) records the grid, exact counts, unavailable states,
  and input/output hashes.
- [Duty rows](stripper_duties.csv), [TPD parent rows](tpd_grid.csv.gz),
  [TPD trial descents](tpd_descents.csv) and [VLE metrics](vle_metrics.csv)
  are flat calculation outputs. Dict-valued CSV fields use JSON.
- [Calculation ledger](calculation_ledger.json.gz) and per-blend TPD ledgers ([MEA+MDEA](tpd_ledger_mea_mdea.json.gz), [DEA+MDEA](tpd_ledger_dea_mdea.json.gz), [MEA+AMP](tpd_ledger_mea_amp.json.gz)) record loading-search
  bubble evaluations, liquid calorics, water checks, each measured and
  predicted CO₂ pressure and every finite-search trial.

Run the following commands from the repository root with the locked wheel
installed using `uv sync --locked`. The generating run uses three worker
processes for the grid sweep. Each bubble solve is shared by both pressure
factors. Native stability trials dominate compute time. The observed
end-to-end run completed in 6 min 42 s with 607 MiB peak aggregate
resident memory sampled across the study process group.

```sh
study=analyses/paper2/nonpz-blends/run.py
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 AGENT_HEAVY_CORES=3 agent-heavy \
  uv run --no-sync python "$study"
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 AGENT_HEAVY_CORES=3 agent-heavy \
  uv run --no-sync python "$study" --replay
```
