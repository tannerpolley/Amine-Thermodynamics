# AMP intercept-release

**Release not admissible**

Objective 74.928158 → 51.869515.
Selected start E.

Criterion applied after the result was seen.

| Released coordinate | Held value | Fitted value | Conditional SE | Change / SE | Active bound |
| --- | ---: | ---: | ---: | ---: | --- |
| pair/bicarbonate-anion/water/k_ij/a0 | 0.1117254 | -1 | — | — | lower |
| pair/carbonate-anion/water/k_ij/a0 | -1 | -0.6558339 | 0.072577 | 4.742 | — |

Water–anion intercepts and slopes refer to 298.15 K. Slopes are in K⁻¹. Dispersion energy divided by Boltzmann’s constant is in K. Conditional SEs apply to the free coordinates.


| Water interaction | T (K) | Reported k | Control k | Conditional SE |
| --- | ---: | ---: | ---: | ---: |
| bicarbonate-anion | 313.15 | 0.170693 | -0.941032 | — |
| bicarbonate-anion | 393.15 | 0.485188 | -0.626537 | — |
| carbonate-anion | 313.15 | -0.970553 | -0.626387 | 0.072577 |
| carbonate-anion | 393.15 | -0.813503 | -0.469337 | 0.072577 |

562 no descent in the finite search, 68 two liquids
41 keys with new second liquids at experiment-supported pressures.
42 keys with second liquids at model states.
Candidate confirmations covered 15 total pressure, 20 partial pressure keys.
Repeated 12 open confirmations. [measured-confirmation-recovery.json.gz](../../amp/intercept-release/phase/measured-confirmation-recovery.json.gz).
Active-bound changes on common coordinates include AMPH-segment-diameter (interior → lower), AMPCOO-segment-diameter (lower → upper), AMP-hydrolysis-enthalpy-increment (lower → upper).

| Start | Initial objective | Replayed objective | Outcome | z | Time (s) |
| --- | ---: | ---: | --- | ---: | ---: |
| E | 74.9282 | 51.8695 | same minimum (converged) | 0 | 66 |
| A | 74.9369 | 51.8695 | same minimum (converged) | 5.81202e-05 | 48 |
| LHS-06 | 1886.33 | 51.8695 | same minimum (converged) | 8.42773e-05 | 95 |
| LHS-45 | 4718.7 | 51.8695 | same minimum (converged) | 8.42289e-05 | 90 |

| Role | Source | Observable | Species | Band | Paired / N | R | A |
| --- | --- | --- | --- | --- | ---: | ---: | ---: |
| fitted | nmr | amount_ratio | carbamate-anion | absorber | 57 / 57 | 1.3432 | 0.86613 |
| fitted | binary | mole_fraction | aminomethylpropanol | absorber | 15 / 15 | 0.90982 | 1.2298 |
| fitted | binary | mole_fraction | aminomethylpropanol | stripper | 11 / 11 | 1.5043 | 1.1147 |
| fitted | binary | pressure |  | absorber | 15 / 15 | 0.95316 | 1.115 |
| fitted | loaded-pressure | pressure |  | absorber | 47 / 47 | 0.5239 | 0.78312 |
| fitted | tong | pressure |  | absorber | 17 / 17 | 0.88523 | 0.98116 |
| fitted | binary | pressure |  | stripper | 11 / 11 | 0.53755 | 1.5376 |
| fitted | hartono-2021-supplemental | pressure |  | stripper | 18 / 18 | 0.5876 | 0.66984 |
| fitted | tong | pressure |  | stripper | 23 / 23 | 0.32229 | 0.84556 |
| not fitted | kundu | partial_pressure | carbon-dioxide | absorber | 51 / 51 | 2.1124 | 2.1636 |
| not fitted | other sources | pressure |  | absorber | 3 / 3 | 0.16873 | 0.8455 |
| not fitted | other sources | pressure |  | stripper | 2 / 2 | 0.57419 | 0.42581 |

| Role | Source | Unit | Paired / N | N for AARD | Reported AARD (%) | Control AARD (%) |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| fitted | binary | Pa | 26 / 26 | 26 | 1.0767 | 1.4481 |
| fitted | binary | dimensionless | 26 / 26 | 26 | 4.7395 | 8.2829 |
| fitted | hartono-2021-supplemental | Pa | 18 / 18 | 18 | 6.85 | 4.5884 |
| fitted | loaded-pressure | Pa | 47 / 47 | 47 | 12.048 | 9.4347 |
| fitted | nmr | dimensionless | 57 / 57 | 57 | 23.447 | 18.235 |
| fitted | tong | Pa | 40 / 40 | 40 | 11.161 | 10.049 |
| not fitted | kundu | Pa | 51 / 51 | 51 | 15.638 | 33.834 |
| not fitted | tong-baseline | Pa | 5 / 5 | 5 | 3.86 | 3.035 |
