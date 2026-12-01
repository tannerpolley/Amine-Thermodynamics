# CO₂ partial pressure over rich aqueous MEA

The reported model underpredicts **22 of 23 static VLE observations held out of its fit**, with a mean signed error of **−34.1%** and an AARD of **34.7%**. At loadings of 0.45–0.50 mol CO₂/mol MEA, all nine held-out VLE predictions are low by **52.2% on average**. The 16 fitted observations in the window average **+4.6%**, with an AARD of **15.2%**. Over all 47 fitted 30 wt% pressures, the AARD is 11.3% (8.3% Hilliard, 16.7% Jou). This is a source-dependent error and is large compared with the fitted errors. [Issue #449](https://github.com/tannerpolley/Amine-Thermodynamics/issues/449)

## Pressure errors by source

| Source | Role in reported fit | N | AARD (%) | Signed mean (%) |
| --- | --- | ---: | ---: | ---: |
| Hilliard (2008) | Fitted | 12 | 11.5 | -2.1 |
| Jou et al. (1995) | Fitted | 4 | 26.4 | +24.7 |
| Aronu et al. (2011) | Held out | 15 | 37.0 | -37.0 |
| Idris et al. (2014) | Held out | 6 | 21.6 | -19.2 |
| Wagner et al. (2013) | Held out | 2 | 56.6 | -56.6 |
| Dugas and Rochelle (2011) | Held out (wetted wall) | 6 | 42.1 | -42.1 |
| Kim et al. (2014) | Held out | 0 of 2 | — | — |

Kim et al. (2014), Table A1-1, reports two in-window subtraction results of −1.41 kPa. Both rows are in the CSV. Their partial pressures are nonphysical, so no relative comparison is defined. The retained Tong, Ma’mun and Xu pressures have zero in-window states.

## Pressure errors by loading and temperature

Each cell gives count / AARD (%) / signed mean error (%). Temperature rows group measured temperatures by their nominal 40 and 60 °C isotherms.

| Window | All static VLE | Fitted static VLE | Held-out static VLE | Dugas wetted wall |
| --- | ---: | ---: | ---: | ---: |
| All states | 39 / 26.7 / -18.2 | 16 / 15.2 / +4.6 | 23 / 34.7 / -34.1 | 6 / 42.1 / -42.1 |
| 0.35–<0.40 | 15 / 17.4 / -5.3 | 8 / 17.7 / +3.1 | 7 / 17.0 / -14.9 | 2 / 20.9 / -20.9 |
| 0.40–<0.45 | 9 / 25.3 / -22.1 | 2 / 8.8 / +5.5 | 7 / 30.0 / -30.0 | 2 / 45.3 / -45.3 |
| 0.45–0.50 | 15 / 36.9 / -28.8 | 6 / 14.0 / +6.2 | 9 / 52.2 / -52.2 | 2 / 60.0 / -60.0 |
| 313.15 K nominal | 31 / 27.2 / -20.8 | 12 / 14.5 / +0.9 | 19 / 35.3 / -34.5 | 3 / 39.4 / -39.4 |
| 333.15 K nominal | 8 / 24.6 / -8.1 | 4 / 17.3 / +15.7 | 4 / 31.9 / -31.9 | 3 / 44.7 / -44.7 |

## Dugas zero-flux pressures

All five issue states are low by 29.8–65.0%, with a mean of −48.1%. The current and historical predictions differ by less than 0.06% at these states. The table compares wheel W bubble-point CO₂ partial pressure with fit A’s retained bulk CO₂ fugacity. The asterisk marks the sixth in-window source row, which is outside the five-state comparison. [Fit A column results](https://github.com/tannerpolley/MEA-Absorption-Column/blob/2b2ddffa60945a4321a6b660f51001d2db3fc104/analyses/species_film/results/runs/dugas_calibration/comparison.json)

| T (K) | Loading (mol/mol) | Dugas p* (Pa) | Wheel W pCO₂ (Pa) | Fit A fCO₂ (Pa) | Wheel W error (%) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 313.15 | 0.351* | 77 | 67.8 | 67.8 | -12.0 |
| 313.15 | 0.432 | 465 | 274.0 | 274.1 | -41.1 |
| 313.15 | 0.496 | 4,216 | 1,473.6 | 1,473.2 | -65.0 |
| 333.15 | 0.351 | 660 | 463.5 | 463.6 | -29.8 |
| 333.15 | 0.432 | 3,434 | 1,732.1 | 1,732.2 | -49.6 |
| 333.15 | 0.496 | 16,157 | 7,293.1 | 7,289.1 | -54.9 |

## Comparison with independent equilibrium cells

Aronu’s Table 4 gives the nearest static observations at the same nominal temperatures. Where two observations bracket the Dugas loading, linear interpolation in log pressure gives the last column. The upper 333.15 K state has only a lower Aronu neighbor. [Aronu et al., §2.1 and Table 4](https://doi.org/10.1016/j.ces.2011.08.042)

| T (K) | Dugas loading (mol/mol) | Dugas p* (Pa) | Nearest Aronu loading (mol/mol) | Nearest Aronu pCO₂ (Pa) | Aronu at Dugas loading (Pa) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 313.15 | 0.351 | 77 | 0.353 | 85.1 | 82 |
| 313.15 | 0.432 | 465 | 0.433 | 380.9 | 375 |
| 313.15 | 0.496 | 4,216 | 0.489 | 2,857.7 | 3,798 |
| 333.15 | 0.351 | 660 | 0.360 | 643.6 | 571 |
| 333.15 | 0.432 | 3,434 | 0.428 | 2,501.4 | 2,785 |
| 333.15 | 0.496 | 16,157 | 0.491 | 13,558.0 | — |

At 313.15 K and 0.496 loading, Aronu gives about 3.80 kPa and Wagner’s headspace measurements bracket the state at 3.27 kPa (0.493) and 6.08 kPa (0.509), giving about 3.70 kPa by the same interpolation. Dugas gives 4.22 kPa, wheel W gives 1.47 kPa, and the fitted Jou and Hilliard series give about 1.38–1.43 kPa by interpolation. At 333.15 K, Aronu already gives 13.56 kPa at the slightly lower loading of 0.491 versus 16.16 kPa for Dugas at 0.496 and 7.29 kPa for wheel W at 0.496. The spread between equilibrium-cell series is material. Dugas reports uncertainties of ±5% in loading and pressure and ±1 K in temperature. Near 0.50 loading, the loading uncertainty and steep pressure rise limit precise comparisons at a nominally common state. [Wagner et al., §2 and Table 6](https://doi.org/10.1021/je301030z), [Dugas and Rochelle, Experimental Methods and Table 1](https://doi.org/10.1021/je101234t), [2013 correction](https://doi.org/10.1021/je400717h)

In absorber calculations, a low equilibrium CO₂ pressure makes the calculated gas-to-liquid driving force too large at the same gas composition. Check the sensitivity of the rich-end driving force to the independent VLE spread before calibrating a rate multiplier. These are equilibrium-pressure comparisons and leave the rate multiplier for wheel W unverified.

## Basis and calculation

- The window is 0.35–0.50 mol CO₂/mol MEA at the nominal 40 and 60 °C isotherms of nominal 30 wt% unloaded MEA. Predictions use the source’s reported temperature and unloaded solvent composition. This includes Hilliard’s nominal-30 wt% row at 31.65 wt% and Dugas’s 7 mol MEA/kg H₂O (29.95 wt%). Wagner loadings are the ratio of the reported CO₂ and MEA molalities. The scored source methods were checked against the Zotero PDFs. [Hilliard, Ch. II and Appendix D.4, pp. 914–915](https://hdl.handle.net/2152/3900), [Jou et al., Experimental and Table 2](https://doi.org/10.1002/cjce.5450730116), [Idris et al., §2.2 and Table 2](https://doi.org/10.1016/j.egypro.2014.11.152)
- Signed error is 100 × (predicted − observed) / observed. The signed mean and AARD are the observation-weighted arithmetic means of signed and absolute errors, respectively. “Held out” means absent from the reported fit objective. Fit agreement is calibration evidence. The other comparisons assess pressure predictions and do not quantify absorber performance.
- [pressure.csv](pressure.csv) keeps pressure, error, source row, solver residual and the static interpolation brackets. The [reported fit declaration](../move/mea/reported/fit/selection.json) selects endpoint `7f9419ad5119ba83c67859c2b5a21c76a842f6ac2c5c7665b5ef0c9de21c9ff7`. Wheel W is Engine `c8867574c4d1dc4f9f35ff9f2186a13c3208c1d3` with SHA-256 `48309bb7e9ccbab1f436c4e294a873e745c368bbe57e8cf14f113ad75cbb574c`. Fitted row identities come from the [fit inventory](../move/mea/reported/fit/manifest.json.gz). The [retained fitted pressures](../move/mea/reported/properties/summary.json.gz), [supplementary population](../move/mea/reported/properties/expanded-pressure.json.gz), and [paired property rows](../move/shared/correlated-pairs/paired-properties.csv) agree for the 37 shared observations at the precision reported here. The transfer-control paired CSV contains zero matching MEA observations.
- Eight states needed an Engine evaluation (six Dugas and two Wagner). Each used the reported endpoint, the 100 kPa reaction standard state, and the existing `source_feed_request` and `pressure_record` declarations for the partial pressure of CO₂ in the incipient vapor. All eight met the declared equilibrium row tolerance. The solver residual checks numerical convergence. The historical fugacity values came from the retained column calculations.

These results await independent review and investigator promotion for manuscript use.
