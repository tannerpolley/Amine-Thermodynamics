# AMP mea-fitted-base

**Bases not discriminated**

Objective 74.928158 → 72.824279.
Selected start LHS-06.

This comparison changes the shared water–anion and carbamate parameters together.

Screened starts and their dispositions are LHS-06 — Bases not discriminated, E — Bases not discriminated, A — Bases not discriminated, LHS-45 — Bases not discriminated.

| Water interaction | T (K) | Reported k | Control k | Conditional SE |
| --- | ---: | ---: | ---: | ---: |
| bicarbonate-anion | 313.15 | 0.170693 | 0.947083 | — |
| bicarbonate-anion | 393.15 | 0.485188 | 0.947083 | — |
| carbonate-anion | 313.15 | -0.970553 | -0.25 | — |
| carbonate-anion | 393.15 | -0.813503 | -0.25 | — |

630 no descent in the finite search
Candidate confirmations covered 9 total pressure keys.
Active-bound changes on common coordinates include AMP-hydrolysis-enthalpy-increment (lower → interior).

| Start | Initial objective | Replayed objective | Outcome | z | Time (s) |
| --- | ---: | ---: | --- | ---: | ---: |
| E | 471.102 | 72.8243 | near-equal (converged) | 0.000726925 | 52 |
| A | 473.616 | 72.8243 | near-equal (converged) | 0.000726857 | 54 |
| LHS-06 | 4692.56 | 72.8243 | same minimum (converged) | 0 | 85 |
| LHS-45 | 5920.47 | 72.8243 | near-equal (converged) | 0.000726636 | 70 |

| Role | Source | Observable | Species | Band | Paired / N | R | A |
| --- | --- | --- | --- | --- | ---: | ---: | ---: |
| fitted | nmr | amount_ratio | carbamate-anion | absorber | 57 / 57 | 0.14931 | 0.90666 |
| fitted | binary | mole_fraction | aminomethylpropanol | absorber | 15 / 15 | 0.10448 | 0.90422 |
| fitted | binary | mole_fraction | aminomethylpropanol | stripper | 11 / 11 | 0.27912 | 0.877 |
| fitted | binary | pressure |  | absorber | 15 / 15 | 0.10452 | 0.94626 |
| fitted | loaded-pressure | pressure |  | absorber | 47 / 47 | 0.036078 | 0.98011 |
| fitted | tong | pressure |  | absorber | 17 / 17 | 0.060359 | 1.004 |
| fitted | binary | pressure |  | stripper | 11 / 11 | 0.10285 | 1.1028 |
| fitted | hartono-2021-supplemental | pressure |  | stripper | 18 / 18 | 0.040934 | 0.98113 |
| fitted | tong | pressure |  | stripper | 23 / 23 | 0.022216 | 0.98633 |
| not fitted | kundu | partial_pressure | carbon-dioxide | absorber | 51 / 51 | 0.076963 | 1.0045 |
| not fitted | other sources | pressure |  | absorber | 3 / 3 | 0.020603 | 0.9794 |
| not fitted | other sources | pressure |  | stripper | 2 / 2 | 0.098618 | 0.90138 |

| Role | Source | Unit | Paired / N | N for AARD | Reported AARD (%) | Control AARD (%) |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| fitted | binary | Pa | 26 / 26 | 26 | 1.0767 | 1.1106 |
| fitted | binary | dimensionless | 26 / 26 | 26 | 4.7395 | 3.9342 |
| fitted | hartono-2021-supplemental | Pa | 18 / 18 | 18 | 6.85 | 6.7207 |
| fitted | loaded-pressure | Pa | 47 / 47 | 47 | 12.048 | 11.808 |
| fitted | nmr | dimensionless | 57 / 57 | 57 | 23.447 | 21.74 |
| fitted | tong | Pa | 40 / 40 | 40 | 11.161 | 11.088 |
| not fitted | kundu | Pa | 51 / 51 | 51 | 15.638 | 15.709 |
| not fitted | tong-baseline | Pa | 5 / 5 | 5 | 3.86 | 3.738 |
