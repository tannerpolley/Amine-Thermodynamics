# PZ Stage 0 on ePC-SAFT 0.1.2

**No-Go for full Stage 0 qualification under the ten-minute search guard.** The solid declarations pass. The hydrate branch peaks at the stoichiometric composition, 3.61 K below Hilliard’s highest hydrate liquidus observation. The bounded penalty fit completed below 0.5 GiB aggregate RSS. Qualification of the full search and full penalty fit remains open. [Issue #454](https://github.com/tannerpolley/Amine-Thermodynamics/issues/454)

| Gate | Outcome on the locked wheel |
| --- | --- |
| 1. A12 replay and search | All 62 Hilliard pressure and 232 NMR predictions replayed. The three-core projection for the historical endpoint is **46.2 min**. Two of 16 sampled states had resolved liquid descents. |
| 2. Penalty memory | **10 optimizer iterations** with all 294 data rows, 30 compressed-liquid penalties and three workers. Peak simultaneous aggregate RSS was **457 MiB**. Memory growth slowed late in the run. The 9,298-penalty endpoint remains untested. |
| 3. Unloaded solids | **3/3** free-solid solves and **77/77** liquidus compositions passed, including both pure endpoints. The hydrate maximum is **320.48 K at 0.44346 PZ mass fraction**. |
| 4. Permittivity | A12 transfers two neutral MEA dielectric parameters to PZ and its neutral zwitterion. Independent aqueous PZ data coverage remains a source-audit question. |

## Phase stability and run cost

The original A12 (F0) reproduces all 294 archived calculated values within 0.05 Pa for pressure and 0.00005 mol/mol for either NMR group. The NMR denominator is total analytical PZ. Each row and its original value are in [a12_replay.csv](a12_replay.csv).

The historical long search used the later F2 start-0 parameter vector. Its archived run took 23,128 s on the older wheel. We used that same endpoint and all 3,614 supplied trials (3,612 native witnesses and two historical composition-only trials), then repeated the 16-state sample on F0. The native optimized search uses `reg.stability`. The supplied bank uses `eq.stability_test` through the existing `phase.native_search` and `SuppliedTrials` paths. A liquid descent is evidence against the selected parent. Its magnitude does not determine the compositions or amounts of two coexisting phases.

The sample covers 12 grid states spanning the concentration range of the original 48 stocks, 313.15–393.15 K, ten CO₂ loadings (0.00001–1.64226 mol/mol PZ), and both pressure factors (1.05 and 3 times bubble pressure). Four measured entries include known historical witnesses. On F2, all 16 optimized searches returned a result. Hilliard 55 and 56 had both optimized liquid descents and negative supplied TPD/RT (−0.0211 and −0.0302). On F0 the corresponding minima were −0.0956 and −0.1106. F0 also had a supplied negative of −0.0379 at the first Ermatchkov NMR state. No sampled grid state showed a descent. The sample deliberately includes the witness states and cannot estimate the prevalence of instability.

On F2, individual searches took **0.14–0.98 s**, with a worker high-water mark of **201 MiB**. The 16-entry batch took **5.0 s**. Of 14.0 summed state-seconds, 9.2 s covered the supplied path (support selection, parent solve, trial preparation, native evaluation and reduction), leaving 4.8 s for the optimized search and remaining per-state work. The full-grid estimate is (8,640 × mean grid time + 440 × mean measured-entry time) / 3. It counts the historical keyed entries, including NMR siblings, and excludes a full archive write. The F0 projection was 46.2 min. Both exceeded the 600 s launch limit. Per-state conditions, availability, times, memory and signed search results are in [stability_timing.csv](stability_timing.csv).

## Penalty fit memory

The original 9,298-row compressed-liquid penalty plus 294 data rows was killed by systemd-oomd on wheel `391dfe5d`. The historical 500-penalty diagnostic rose from 0.92 to 1.70 GiB over five evaluations. The closed Engine issue records the measurements. [Engine validation issue #1378](https://github.com/tannerpolley/epcsaft-validation/issues/1378)

This probe uses the interrupted fit’s F2 start, 12 coordinates, original NMR covariance, unit weights, stability scale 0.01, and both compression factors. Six penalty declarations exercise the first NMR entry, Hilliard 55 and the highest-temperature rich stock. Another 24 are spaced uniformly in the archived declaration order. The bounded fit took **71.7 s** including startup and telemetry, stopped at the requested 10-iteration limit, and reduced the objective from 20,614.59 to 20,612.94. Final stability cost was 1.81, with zero failed optimizer trials.

| Native evaluation | 1 | 2 | 5 | 9 | 13 | 17 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Aggregate RSS (MiB) | 313 | 396 | 414 | 432 | 435 | 455 |

The three native processes emit an evaluation event after each row sweep. A 25 ms poll reads each process’s `VmRSS` and `VmHWM` at that event. The table aligns the workers by evaluation number. Their events can finish at different times, so the aligned sum can slightly exceed the largest simultaneously sampled sum. Shared pages count in each process’s RSS. The observed growth over the final five complete evaluations was 20.1 MiB. These measurements establish the footprint of the bounded fit. They cannot establish a leak-free long run or the memory requirement of a fit with 310 times as many penalty rows. [Memory profile](memory_profile.csv)

## Unloaded solid–liquid equilibrium at 1 bar

The liquid uses A12’s PZ-specific parameters and the six frozen Paper 1 shared species. The runner reads the hash-verified reported Fit A common parameters and R1–R3. The historical F0 and Paper 1 documents contain identical shared component records. Their water–bicarbonate and water–carbonate pair laws differ. At zero CO₂ those ions are absent. Replaying the boundary with historical F0 gives the same liquidus curve. The liquid admits water autoionization and both PZ protonation equilibria. The original laws are extrapolated into the ice region.

The three native `eq.Solid` formulae release H₂O, PZ + 6 H₂O and PZ, respectively. All three reference pressures equal the calculation pressure, so the required positive trial solid molar volume (0.0001 m³/mol) has zero Poynting contribution. Ice Ih uses this generic solid declaration, a 273.15 K pure-water anchor and constant 6.01 kJ/mol fusion enthalpy. This supplies the ice law independently of the DSC heating peaks. The Engine’s biphenyl and mirabilite examples establish the native molecular and hydrate interfaces at the locked commit. [Engine examples](https://github.com/tannerpolley/epcsaft/tree/38fba6d496b64f932c3235359f86fc4ffa7393cf/engine/tests/equilibrium) · [IAPWS ice Ih release, Tables 1 and 6](https://iapws.org/public/documents/S1atB/Ice-Rev2009.pdf)

At each source temperature the pinned-solid solve with ln K = 0 gives ln Q = ln(10) × saturation index. Ordinary least squares fits **ln K = a + b/T** to the hydrate and anhydrous branch values separately, keeping both replicate rows. Water uses the pure-liquid reference and dissolved PZ uses the A12 infinite-dilution mole-fraction reference. The coefficients reflect that convention. For each overall composition the runner solves for the highest-affinity admissible solid to reach zero saturation index. Free-solid solves 0.5 K below onset at mass fractions 0.04, 0.30 and 0.75 precipitated the expected phase and closed both analytical balances on a 1 kg feed.

| Source liquidus branch | Rows | a | b (K) | MAE of predicted liquidus (K) | MAE of source-assigned branch (K) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ice | 5 | 2.6463 | −722.84 | 6.50 | 8.18 |
| PZ·6H₂O | 30 | 18.1600 | −5,574.18 | 2.17 | 2.17 |
| Anhydrous PZ | 10 | −10.0243 | 5,072.01 | 1.93 | 2.64 |

All 45 comparisons returned temperatures. Hilliard Fig. 5.3-3 places the branch changes near mass fractions 0.08 and 0.60. We assign points through 0.0789 to ice, 0.1466–0.5952 to hydrate and 0.6250–0.7713 to anhydrous PZ. The predicted crossings are **0.0697 at 270.11 K** and **0.6343 at 310.80 K**. Where a crossing moves across a measured composition, the equilibrium liquidus and the temperature of the source-assigned branch differ. Both residuals are retained by row. [SLE results](sle_results.csv)

Maximizing the hydrate branch with a free composition gives **0.44346**, the same composition obtained from 86.13/(86.13 + 6 × 18.01528). Its **47.33 °C** peak compares with **50.94 °C** at 0.4590 in sample 10A. The anhydrous branch rises past the hydrate peak and extrapolates to **380.85 K** at pure PZ. Appendix I.1 ends at 0.7713. The experimental range above the pure-ice point lacks a descending ice liquidus. The table records −0.32 °C solidus and +4.14 °C liquidus for pure water. Hilliard used DSC heating at 5 °C/min and assigned transition temperatures from peak maxima (§5.3, PDF pp. 144–150). Solidus observations are retained as a separate column and did not enter either fit. All errors here are in-source comparisons. The planned second source and loaded boundaries are outside Stage 0.

## Primary input and dielectric provenance

Hilliard (2008), *A Predictive Thermodynamic Model for an Aqueous Blend of Potassium Carbonate, Piperazine, and Monoethanolamine for Carbon Dioxide Capture from Flue Gas*, Appendix I.1, PDF pp. 1008–1009 (printed pp. 951–952). The local PDF text and rendered table pages were checked, including dates, A/B replicates, four-place PZ mass fractions and both temperature columns in °C. Every CSV row records the Zotero parent `DNQUPRMT`, attachment `LB7LUETY` and PDF SHA-256 `728f506faaca36a0f5b3ec4162c1aa6f8ffc49af98871bb2da2fe573fc39df61`. [Primary transcription](hilliard_2008_pz_sle.csv)

The A12 density–temperature permittivity model gives both PZ and neutral protonated PZ carbamate the MEA coefficients 0.7309866 L/mol and 1019.0803 K. Water retains 0.3777 L/mol and 1403 K. Hartono (2021) Table 8, row 5 and footnote, explicitly use an MEA correlation. Hilliard (2008) §6, PDF pp. 175–176, uses a piperidine-based estimate. Neither provides a measured aqueous PZ permittivity series for fitting this volume–temperature pair. The parallel source audit owns broader source coverage. [Existing dielectric assessment](../../../../pz_scoping/sources/dielectric-and-uncertainty.md)

## Reproduction

Run from the repository root on Linux. The runner verifies installed Engine bytes against the lock, limits each BLAS/OpenMP team to one thread, and restricts the study process tree to three CPUs. The process group has a 540 s wall guard. The penalty probe has an 8 GiB RSS guard, a native 125 s limit and a 170 s external limit. This checkout completed the full probe in 97 s.

```bash
AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1 uv run --locked python analyses/amines/results/prototype/pz-stage0/run.py
```

[a12_inputs.zip](a12_inputs.zip) contains selected numerical inputs recovered from `589cc363b5ec4f2c65a6372fa977263dd3be05e4` (parent of `1237a7e6a`). Files from `analyses/pz_transfer/inputs/part-ii-345/shared/` keep their original names and bytes. The later historical search/penalty endpoint is `results/retransfer-345/start-0/unpenalized/stage-0/parameters.json` (SHA-256 `b0310ca2…`). Its bank is `results/retransfer-345/split-record.json` (`eda62c48…`), and the bounded penalty subset comes from `results/retransfer-345/compressed-penalty-declarations.json` (`3c73bf6c…`). The runner expands this archive only in a temporary directory. The numerical and resource summaries are in [summary.json](summary.json). [Locked Engine commit](https://github.com/tannerpolley/epcsaft/commit/38fba6d496b64f932c3235359f86fc4ffa7393cf)
