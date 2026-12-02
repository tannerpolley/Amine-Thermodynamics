# Transfer of shared ePC-SAFT parameters

**Campaign verdict under issue #424. Transfer fails.**

Arm 1B decides the transfer verdict for each amine. Arm 1A releases the water–anion intercepts. Its criterion was applied after the result was seen. Arm 2 transfers the MEA-fitted parameter set.

R and A in this table are from the selected endpoint's eligible group with the largest R. R is the mean change in prediction divided by the reported model's mean error. A is the control model's mean error divided by the same denominator. The arm tables retain all groups, their row counts and ratios.

| Amine | Arm | Objective, reported → control | Largest R | A at largest R | New split keys at experiment-supported pressures | Ordered line | Disposition |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| DEA | [1A, retrospective](dea-intercept-release.md) | 2.60812 → 2.59088 | 0.0451 | 0.9906 | 0 | 6 | Transfer holds at the reported model resolution |
| DEA | [1B](dea-full-release.md) | 2.60812 → 2.02415 | 0.8375 | 0.9676 | 0 | 6 | Transfer holds at the reported model resolution |
| DEA | [2](dea-mea-fitted-base.md) | 2.60812 → 2.27122 | 0.5333 | 1.0171 | 0 | 6 | Bases not discriminated |
| MDEA | [1A, retrospective](mdea-intercept-release.md) | 17.4651 → 15.5701 | 1.3355 | 1.7825 | 0 | 6 | Transfer holds at the reported model resolution |
| MDEA | [1B](mdea-full-release.md) | 17.4651 → 14.9736 | 1.0948 | 0.4972 | 0 | 3 | Transfer fails |
| MDEA | [2](mdea-mea-fitted-base.md) | 17.4651 → 21.1282 | 0.8864 | 1.8811 | 0 | 6 | Bases not discriminated |
| AMP | [1A, retrospective](amp-intercept-release.md) | 74.9282 → 51.8695 | 2.1124 | 2.1636 | 41 | 1 | Release not admissible |
| AMP | [1B](amp-full-release.md) | 74.9282 → 48.4349 | 2.9402 | 2.9117 | 145 | 1 | Release not admissible |
| AMP | [2](amp-mea-fitted-base.md) | 74.9282 → 72.8243 | 0.2791 | 0.8770 | 0 | 6 | Bases not discriminated |

Split counts are by observation key, including aliases. Fixed-pressure observations can count at measured or assigned pressures. Total-pressure observations count at their observed pressures.

## Transfer verdicts by amine

- **DEA**. Transfer holds at the reported model resolution.
- **MDEA**. Transfer fails.
- **AMP**. Release not admissible.

## Searches repeated on the locked wheel

The fits and phase screens are from Engine `c8867574`. The searches left open there were repeated at the same endpoints. The table gives the status before and after.

| Amine | Arm | Engine | Pending keys | New split keys | Ordered line |
| --- | --- | --- | ---: | ---: | --- |
| MDEA | 1A, retrospective | `c8867574` | 2 | 0 | 0 (6 provisional) |
| MDEA | 1A, retrospective | `38fba6d4` | 0 | 0 | 6 |
| AMP | 1B | `c8867574` | 2 | 143 | 0 (1 provisional) |
| AMP | 1B | `38fba6d4` | 0 | 145 | 1 |

The states and residuals are in [phase confirmations](phase-confirmations.md).

## MDEA full-release Merkley heat check

At 388.71 K and 1.121 MPa, six matched comparison rows give a heat MAE of 3.111 → 1.547 kJ/mol, R = 1.095 and A = 0.4972. Both 277-row objective replays exclude the six identities. The six 422.04 K predictions are unavailable at both endpoints and contribute zero rows to each mean. The sole deciding gain meets the owner's A ≤ 0.5 and R ≥ 1 rule.

A is 0.56% below the pre-stated cutoff. Omitting one paired row at a time gives A = 0.367–0.662 and R = 0.954–1.288. 2 of the six omissions satisfy both cutoffs. The six comparison rows represent three measured heats from Merkley Figure 3, evaluated at the fixed half-load and saturation-capped bases. The 20 and 40 wt% capped cases retain source identities `fit:127` and `fit:128`, with comparison roles in both wheel W declarations.

Merkley, Christensen and Izatt (1987), Table 1 and Figure 3 (printed pp. 439 and 441, Zotero PDF ED7IMI2E), report the test conditions and sub-saturation heats. Their calorimetric accuracy estimate is ±5%, about 3 kJ/mol for the three heats (p. 439). The retained digitization uncertainty is 0.3 kJ/mol. The 1.564 kJ/mol change in MAE measures agreement with this source on the declared rows.

| Sensitivity calculation | R | A |
| --- | ---: | ---: |
| fixed half-load, three rows | 0.7382 | 0.2618 |
| saturation-capped, three rows | 2.2148 | 1.2366 |
| Omit both rows at -63.3 kJ/mol | 1.2478 | 0.8160 |
| Omit both rows at -62 kJ/mol | 0.9604 | 0.4416 |
| Omit both rows at -59.2 kJ/mol | 1.1461 | 0.3894 |
| MDEA full release, start E | 1.0948 | 0.4972 |
| MDEA full release, start A | 1.0948 | 0.4972 |
| MDEA full release, start LHS-46-displaced | 1.0948 | 0.4972 |

Each sensitivity calculation uses the same reported predictions on its row set. The tied starts reproduce the displayed ratio. The original cutoffs apply to all six rows.

## Arm 2 starting points

AMP starts below are recipient refits with the same MEA donor. The donor itself was fitted once and carried into all three amines.

| AMP start | Largest R | A at largest R | Supplied searches with no descent | New split keys at experiment-supported pressures | Line |
| --- | ---: | ---: | ---: | ---: | ---: |
| LHS-06 | 0.2791 | 0.8770 | 630 | 0 | 6 |
| E | 0.2788 | 0.8771 | 630 | 0 | 6 |
| A | 0.2788 | 0.8771 | 630 | 0 | 6 |
| LHS-45 | 0.2788 | 0.8771 | 630 | 0 | 6 |

A, E, LHS-06 and LHS-45 give the same AMP disposition for the retained MEA donor. DEA and MDEA also give line 6 at their selected recipient endpoints. These screens apply to the retained MEA donor parameters.

The MEA donor finite searches showed no descent in 2,484 grid and 321 measured states. The separate census passed 157 two-phase and 5 single-liquid states.

- [MEA donor phase record](../../mea/water-bicarbonate-ablation/phase/summary.json.gz)

## Records

The R and A tables use paired rows by identity. They report temperature bands and retain unavailable predictions in the row-level CSV. Phase searches are finite numerical checks. The gain and loss comparisons use existing observations. The analysis awaits independent review and investigator promotion.

- [Paired property predictions](paired-properties.csv)
- [Source groups and temperature bands](source-groups.csv)
- [Exact results, fits and phase counts](summary.json.gz)
- [Phase confirmations and repeated searches](phase-confirmations.md)
- [Issue #424 and the pre-stated decision rule](https://github.com/tannerpolley/Amine-Thermodynamics/issues/424#issuecomment-7287545290)
