# AMP full-release

**Release not admissible**

Objective 74.928158 → 48.434937.
Selected start E.

| Released coordinate | Held value | Fitted value | Conditional SE | Change / SE | Active bound |
| --- | ---: | ---: | ---: | ---: | --- |
| pair/bicarbonate-anion/water/k_ij/a0 | 0.1117254 | -0.8442608 | 15.503 | -0.06166 | — |
| pair/carbonate-anion/water/k_ij/a0 | -1 | -0.1620118 | 21.361 | 0.03923 | — |
| component/carbamate-anion/dispersion_energy_over_k | 203.871 | 330.8343 | 135.08 | 0.9399 | — |
| pair/carbamate-anion/water/k_ij | -0.1660579 | 0.1764332 | 1.6114 | 0.2125 | — |
| pair/carbonate-anion/water/k_ij/a1 | 0.00196313 | -0.005798608 | 0.0044898 | -1.729 | — |

Water–anion intercepts and slopes refer to 298.15 K. Slopes are in K⁻¹. Dispersion energy divided by Boltzmann’s constant is in K. Conditional SEs apply to the free coordinates.

The intercept–slope conditional correlation for water–carbonate-anion is -0.4822.

| Water interaction | T (K) | Reported k | Control k | Conditional SE |
| --- | ---: | ---: | ---: | ---: |
| bicarbonate-anion | 313.15 | 0.170693 | -0.785293 | 15.503 |
| bicarbonate-anion | 393.15 | 0.485188 | -0.470798 | 15.503 |
| carbonate-anion | 313.15 | -0.970553 | -0.248991 | 21.328 |
| carbonate-anion | 393.15 | -0.813503 | -0.71288 | 21.158 |

468 two liquids, 162 no descent in the finite search
145 keys with new second liquids at experiment-supported pressures.
421 keys with second liquids at model states.
Candidate confirmations covered 89 total pressure, 51 partial pressure keys.
Repeated 21 open confirmations. [measured-confirmation-recovery.json.gz](../../amp/full-release/phase/measured-confirmation-recovery.json.gz), [three-phase-amount-starts.json.gz](../../amp/full-release/phase/three-phase-amount-starts.json.gz).
Engine `c8867574` left 2 keys pending at line 0. [Repeated searches](../../amp/full-release/phase/open-searches-38fba6d4.json.gz) on Engine `38fba6d4` settled 2 keys.
Active-bound changes on common coordinates include AMPH-segment-diameter (interior → lower), AMPCOO-segment-diameter (lower → upper), AMP-hydrolysis-a (interior → upper), AMP-hydrolysis-enthalpy-increment (lower → upper).

| Start | Initial objective | Replayed objective | Outcome | z | Time (s) |
| --- | ---: | ---: | --- | ---: | ---: |
| E | 74.9282 | 48.4349 | same minimum (converged) | 0 | 149 |
| A | 74.9369 | 48.4349 | same minimum (converged) | 6.88342e-05 | 212 |
| LHS-06 | 5159.37 | 48.4349 | same minimum (converged) | 2.75327e-05 | 145 |
| LHS-45 | 5395.28 | 48.4349 | same minimum (converged) | 0.000117049 | 261 |

| Role | Source | Observable | Species | Band | Paired / N | R | A |
| --- | --- | --- | --- | --- | ---: | ---: | ---: |
| fitted | nmr | amount_ratio | carbamate-anion | absorber | 57 / 57 | 1.5344 | 1.0132 |
| fitted | binary | mole_fraction | aminomethylpropanol | absorber | 15 / 15 | 0.52626 | 0.96726 |
| fitted | binary | mole_fraction | aminomethylpropanol | stripper | 11 / 11 | 1.0252 | 0.90783 |
| fitted | binary | pressure |  | absorber | 15 / 15 | 0.54336 | 0.94401 |
| fitted | loaded-pressure | pressure |  | absorber | 47 / 47 | 0.70913 | 0.68655 |
| fitted | tong | pressure |  | absorber | 17 / 17 | 1.3993 | 1.1259 |
| fitted | binary | pressure |  | stripper | 11 / 11 | 0.37068 | 1.3707 |
| fitted | hartono-2021-supplemental | pressure |  | stripper | 18 / 18 | 0.76343 | 0.67474 |
| fitted | tong | pressure |  | stripper | 23 / 23 | 0.45143 | 0.81536 |
| not fitted | kundu | partial_pressure | carbon-dioxide | absorber | 51 / 51 | 2.9402 | 2.9117 |
| not fitted | other sources | pressure |  | absorber | 3 / 3 | 0.10016 | 0.90486 |
| not fitted | other sources | pressure |  | stripper | 2 / 2 | 0.38078 | 0.61922 |

| Role | Source | Unit | Paired / N | N for AARD | Reported AARD (%) | Control AARD (%) |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| fitted | binary | Pa | 26 / 26 | 26 | 1.0767 | 1.2664 |
| fitted | binary | dimensionless | 26 / 26 | 26 | 4.7395 | 5.5321 |
| fitted | hartono-2021-supplemental | Pa | 18 / 18 | 18 | 6.85 | 4.6219 |
| fitted | loaded-pressure | Pa | 47 / 47 | 47 | 12.048 | 8.2713 |
| fitted | nmr | dimensionless | 57 / 57 | 57 | 23.447 | 23.418 |
| fitted | tong | Pa | 40 / 40 | 40 | 11.161 | 10.502 |
| not fitted | kundu | Pa | 51 / 51 | 51 | 15.638 | 45.534 |
| not fitted | tong-baseline | Pa | 5 / 5 | 5 | 3.86 | 3.3372 |
