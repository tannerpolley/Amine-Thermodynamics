# Paper 2 single-amine baseline and Jou branch diagnosis

## Jou high-loading continuation

All nine previously unavailable CO₂ partial-pressure predictions from [#463](https://github.com/tannerpolley/Amine-Thermodynamics/issues/463) remain unavailable for vapor–liquid scoring. Five liquid–vapor paths reach a loading fold at 298.15 K. Four reach the native vapor-kind admission boundary at 313.15 K. An independent temperature continuation reaches all nine target feeds and closes the equations with residuals from $8.53\times10^{-14}$ to $2.27\times10^{-13}$, but each of its CO₂-rich roots has an intervening negative pressure–density slope along the fixed-composition path from the dilute limit. The target aqueous and CO₂-rich densities remain distinct. This establishes the observed branch failure for the frozen models and the tested paths.

The comparison uses 30 wt% unloaded MEA and Jou's canonical mol CO₂/mol MEA loadings, as used by the original all-VLE ledger. The reported observations are CO₂ partial pressures. The source's total cell-pressure settings for these rows are 10, 15, and 20 MPa. Jou obtained gas partial pressure after subtracting an estimate of solvent vapor pressure. The native boundary pressures are model total pressures. [Jou et al., Table 2, p. 142 and experimental method, pp. 140–141](https://doi.org/10.1002/cjce.5450730116)

| Model | T (K) | α | Observed CO₂ (MPa) | Anchored vapor branch limit (MPa) | Fixed-P liquid-parent minimum resolved TPD/RT |
|---|---:|---:|---:|---|---:|
| S1 | 298.15 | 1.247 | 19.936 | Loading fold, 6.6543 | −0.10146 |
| S1 | 298.15 | 1.209 | 14.955 | Loading fold, 6.6543 | −0.04652 |
| S1 | 313.15 | 1.180 | 19.914 | Vapor-kind refusal, about 11.44 | −0.04231 |
| PAS′-SO | 298.15 | 1.247 | 19.936 | Loading fold, 6.6545 | −0.23786 |
| PAS′-SO | 298.15 | 1.209 | 14.955 | Loading fold, 6.6545 | −0.17905 |
| PAS′-SO | 298.15 | 1.170 | 9.973 | Loading fold, 6.6545 | −0.10985 |
| PAS′-SO | 313.15 | 1.180 | 19.914 | Vapor-kind refusal, about 11.56 | −0.17729 |
| PAS′-SO | 313.15 | 1.132 | 14.945 | Vapor-kind refusal, about 11.56 | −0.08685 |
| PAS′-SO | 313.15 | 1.097 | 9.969 | Vapor-kind refusal, about 11.56 | −0.00984 |

The native CO₂-feed brackets locate the 298.15 K folds at approximately 1.19754 mol for S1 and 1.13041 mol for PAS′-SO on the original analytical feed basis. Just below the limits, both vapor-side roots are near 6.7 kmol/m³. At approximately 6.521 MPa the target feeds already admit a lower-Gibbs aqueous and CO₂-rich dense split with CO₂-rich densities near 17.36 kmol/m³. At 313.15 K the native vapor declaration refuses the high-density branch after CO₂ feed reaches approximately 1.1532–1.1534 mol for S1 and 1.0916–1.0918 mol for PAS′-SO. Fixed-pressure liquid-pair declarations above the refusal boundary admit a lower-Gibbs split with CO₂-rich densities of 16.60–16.67 kmol/m³ and equilibrium residuals below $6\times10^{-14}$. The target pressure–density scans from temperature continuation have minimum slopes from −498.4 to −1.10 Pa per mol/m³. These checks distinguish a lost vapor branch from a trivial coalesced aqueous/CO₂-rich solution or a hard pressure ceiling. The finite native searches establish the reported branches and witnesses. They do not characterize global phase topology.

The [CSV ledger](jou_diagnostics.csv) includes the retained failure signatures, branch pressures and brackets, densities and residuals below each branch end, disconnected target roots, and fixed-pressure flash evidence. The [complete replay](jou_diagnostics.json.gz) includes the temperature and loading paths, each attempted initialization and split, native TPD trials, and the fixed-composition pressure–density traces. PAS′-SO uses the [selected #463 start B](../../amines/results/prototype/epcsaft-salting-out-co2-ion/summary.json) that generated the retained pressure results. Start A was the alternate retained joint fit. Several probes lie above the model's 10 MPa candidate pressure window and the 298.15 K cases lie below its 313.15 K working range. They diagnose extrapolated model behavior.

### Pressure scores after continuation

The new trials contribute zero additional eligible vapor–liquid rows. The AARD and signed bias changes are both zero for every cohort. The canonical counts include the out-of-window observations in the full inventory.

| Model and cohort | Scored / total | AARD (%) | Signed bias (%) |
|---|---:|---:|---:|
| S1, all VLE canonical | 366 / 441 | 32.24 | −8.09 |
| PAS′-SO, all VLE canonical | 363 / 441 | 29.76 | +9.60 |
| S1, all VLE in declared window | 366 / 369 | 32.24 | −8.09 |
| PAS′-SO, all VLE in declared window | 363 / 369 | 29.76 | +9.60 |
| S1, Jou canonical | 91 / 124 | 26.77 | +7.95 |
| PAS′-SO, Jou canonical | 88 / 124 | 31.18 | +25.57 |
| S1, Jou original GC-first cohort | 17 / 17 | 18.03 | +11.33 |
| PAS′-SO, Jou original GC-first cohort | 17 / 17 | 29.34 | +27.38 |

## Frozen single-amine stripper screen

The [#464](https://github.com/tannerpolley/Amine-Thermodynamics/issues/464) single-amine replay recomputes the three duty terms and their total, with zero binary64 differences in all 60 values. All 35 native endpoint TPD classifications reproduce, and no endpoint has a resolved descent. The available TPD census for each row comprises the absorber exit and three paired lean and rich stripper endpoints. Conditions are 40 °C with 5 kPa absorber CO₂, 10 kPa stripper lean CO₂ and a 10 K cross-exchanger approach. [Duty verification](duty_replay.json) · [Owning #464 screen](../../amines/results/prototype/epcsaft-high-t-caloric-reaction-unlock/README.md)

| Model | Unloaded amine mass fraction | 110 °C | 120 °C | 130 °C |
|---|---:|---:|---:|---:|
| AMP Fit A | 0.30 | 2.565 | 2.480 | 2.404 |
| MEA P0 | 0.30 | 2.823 | 2.677 | 2.574 |
| MEA PAS′ | 0.30 | 2.793 | 2.656 | 2.557 |
| DEA Fit A | 0.30 | 2.911 | 2.800 | 2.710 |
| MDEA Fit A | 0.50 | 2.958 | 2.837 | 2.702 |

Duty units are GJ/t CO₂. At 403.15 K, the organic reactions are beyond their adopted source characterization intervals. MEA R4/R5 end at 323.15 K, DEA dissociation at 323.15 K and hydrolysis at 331 K, MDEA dissociation at 368 K, and AMP dissociation and hydrolysis at 353.22 and 373.15 K. These limits also condition the 383.15 and 393.15 K hot endpoints. The executable windows, water caloric extension, and inorganic source ranges are documented in #464. The adopted organic coverage is distinct from the direct DEA/MDEA protonation calorimetry that reaches 422.1 K. [Reaction sources and application bounds](../../amines/results/prototype/epcsaft-high-t-caloric-reaction-unlock/README.md#reaction-sources-and-application-bounds)

## Packet fields and replay

The [JSON packet](single_amine_packet.json) has `schema_version` set to 1, the locked Engine identity, a verified inventory of repository-relative inputs and their SHA-256 digests, the five baseline systems, and the #463 diagnostic systems and ledger. The [comparison CSV](single_amine_packet.csv) gives one row per baseline system. A pressure cohort names its observation quantity and dataset. AMP uses Hartono's partial pressure, DEA uses the Kennard–Meisen CO₂ pressure proxy, MDEA uses Kuranov's 413 K total pressure and the two MEA arms use the canonical MEA partial-pressure inventory. Named secondary cohorts keep distinct pressure bases and source roles visible.

Every primary or secondary metric object uses the fields and definitions in [packet_schema.py](packet_schema.py). All three error metrics share the available denominator of approved, finite, positive observed/predicted pairs. The TPD census counts parents with a resolved descent, even when several native trials identify the same parent. The depth is the positive magnitude in RT units of the most negative resolved trial. Use null for unavailable error, depth, duty or uncertainty values, with zero denoting an actual zero. Fit-chart coordinates report retained values, bounds and conditional SEs when available. Recentered shift coordinates follow their endpoint chart convention and the physical declaration remains in the hashed source record.

From the repository root, reproduce the five-row packet with:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 AGENT_HEAVY_CORES=3 PYTHONPATH=.:src
packet_dir=analyses/paper2/packet-and-salting-out
agent-heavy uv run --no-sync python "$packet_dir/diagnose_jou.py" --workers 3
agent-heavy uv run --no-sync python "$packet_dir/replay_duties.py"
uv run --no-sync python "$packet_dir/build_packet.py"
```

The default assembler reuses and verifies the retained numerical ledgers. The diagnostic cost is dominated by native continuation and stability/flash solves. The duty replay uses the existing screen for only five cases and skips all blend and other high-temperature measurement replays. The retained SHA-256 input inventory identifies the original #463/#464 and Paper 1 records and the two replay outputs. The wheel check verifies both the archive in the lock and its installed Engine files.

To add systems in one command, give each producer JSON fields `schema_version` (set to 1), `wheel`, `inputs` and `systems`. Write the packet with `packet_schema.write_packet`. This emits the required bare-hex `.json.sha256` companion. Each system includes unique `id`, `system`, `model`, `model_provenance`, `parameters`, `pressure_cohort`, `tpd_cohort`, `metrics` and `notes`. Optional `cohorts` maps names to the same metrics object. Each parameter provides `id`, `value`, `lower`, `upper` and `conditional_se`, with optional `unit`. Assembly verifies each added packet and its sources, rejects duplicate system IDs and emits JSON, a SHA-256 companion and a comparison CSV in system-ID order.

```bash
uv run --no-sync python "$packet_dir/build_packet.py" \
  --add-packet "$non_pz_blends_packet" --add-packet "$pz_refit_packet" \
  --add-packet "$pz_solids_packet" --add-packet "$cesar1_packet" \
  --add-packet "$mdea_pz_packet" --output "$packet_dir/paper2_packet.json"
```
