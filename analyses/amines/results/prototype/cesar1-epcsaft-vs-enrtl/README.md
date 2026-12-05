# CESAR1 pressure, heat and precipitation

**The frozen AMP and PZ endpoints do not transfer quantitatively to CESAR1 CO₂ partial pressure.** On Hartono's 43 measured partial pressures, mean absolute relative deviations (AARD) are 133% for C0, 303% for C1 and 131% for C2. Hartono, Yi and Morlando report **11.5%, 20.1% and 14.6%**, respectively, after regressing e-NRTL on these data. The neutral blend interaction improves unloaded freezing and boiling but degrades loaded pressure. Adding the cross-ion interaction recovers approximately the C0 pressure surface. All three fluids have a resolved dense-phase descent at 80 °C and rich loading. These results do not qualify a stripper or absorber design model.

| Dataset or outcome | C0 | C1 | C2 | Published e-NRTL comparison |
|---|---:|---:|---:|---|
| Hartono CESAR1 partial P, all 43 | 133.1% | 303.1% | 131.2% | Hartono 11.5%, Yi 20.1%, Morlando 14.6%, all fitted |
| Same campaign, 13 held-out points at 353 K | 69.1% | 310.2% | 66.3% | No separate published holdout score |
| Brúder CESAR1 partial P, 49 independent points | 125.0% | 295.0% | 123.3% | Yi 29.4%, Morlando 25.0%, fitted |
| Hartono total P, 79 CESAR1 points | 19.5% | 35.8% | 20.1% | Published own-work scores pool blends |
| Hartono total P, all 276 blend points | 24.5% | 33.8% | 24.6% | Hartono 10.2%, Yi 20.4%, fitted |
| Tong total P, 99 points | 16.1% | 13.4% | 16.2% | Yi 23.7%, fitted |
| Hartono CESAR1 heat, 44 points | 10.1% | 9.1% | 10.2% | Hartono predicted heat without publishing an AARD for this panel |
| Hartono heat, both blends in Yi Fig. 7, 85 points | 9.4% | 8.7% | 9.5% | Yi reports approximately 7.3% in discussion; exact scoring mask unpublished |
| Morlando heat, 128 printed values from three blends | 19.6% | 17.9% | 19.8% | Morlando 10.2%, fitted, 129 points reported |
| Unloaded ternary total P, 36 points | 2.1% | 1.2% | 2.1% | Hartono 2013 Table 9 |
| Unloaded first-solid onset MAE, 24 points | 6.68 K | 2.32 K | 6.60 K | Fosbøl Table 3 |
| Correct first solid, of 17 ice + 7 hydrate | 5 + 7 | 8 + 7 | 5 + 7 | Each count uses the measured phase assignment |

C0 uses no blend observations. C1 uses only unloaded observations. C2 also uses 30 partial pressures at 313 and 333 K. Its all-43 AARD mixes fitted and withheld points. The total-pressure and heat AARDs use observations outside the objective. Some have the same nominal temperature and loading as the partial-pressure fit. The independent Tong campaign illustrates why total pressure alone gives an incomplete assessment of CO₂ solubility.

[Isotherms (PDF)](figures/fig1_cesar1_isotherms_epcsaft_vs_data.pdf) · [Benchmark (PDF)](figures/fig2_cesar1_vs_enrtl_benchmark.pdf) · [Liquidus (PDF)](figures/fig3_cesar1_sle_boundary.pdf) · [Numerical summary](summary.json)

## Model, estimation and heat basis

The model uses the 15-species union of frozen Paper 1 AMP fit A and fixed-shared PZ A12. The PZ archive SHA-256 is 7285551c2f859ecb0e468e3404c328b668ce1d30f8789a9a3bd02483b04ccb39 and the compressed AMP endpoint SHA-256 is 3cdbac1d2d36bee0651e564788b162cd1d35be38c9f575cf4a4166d7404e7ad6. The existing assembler supplies unlike-amine cross-association. The aqueous reference balances charge including diprotonated PZ. Only H₂O, CO₂, AMP and PZ enter the loaded vapor. Every blend dispersion interaction starts at zero. The default feed contains 5 mol AMP and 2.5 mol PZ per kg water, per Hartono Table 4. Loading throughout is mol CO₂ per mol AMP + PZ, except for explicitly preserved Li source values per mol alkalinity.

The C1 objective gives equal total weight to the 36 squared log total-pressure ratios and the 24 squared dissolution affinities (ln Q − ln K) of the **observed** solid at the observed temperature. It includes the suspect printed +0.25 °C ice point. C2 retains these two blocks and gives the 30 loaded log partial-pressure ratios equal block weight. The two dimensionless coordinates are AMP–PZ and AMPH⁺–PZCOO⁻. The prototype bounds of ±0.15 restrict the unlike dispersion energy to within 15% of the combining value. These are modeling choices. Reported observational uncertainties are preserved separately. C1 reaches −0.150. From (−0.03, −0.04) and (+0.04, +0.08), C2 reaches (−0.00250, −0.150) with the same objective to displayed precision. The free neutral coordinate has conditional linearized SE 0.0249 given the active ion bound. Releasing both directions in the local curvature calculation gives nominal SEs of 0.033 and 0.477. Bound saturation and weak curvature preclude interpreting the ion coefficient as a measured interaction. [Fit starts and endpoints](fits.json)

Differential heat uses the **isobaric Gibbs–Helmholtz derivative** of the chemical potential of transferred CO₂. Each experimental loading first defines a bubble pressure. At this fixed pressure and feed, the two re-equilibrated liquids at T ± 0.1 K give the slope of ln(f_CO₂,liquid / f_CO₂,pure gas) against inverse temperature. Multiplying by −R gives the positive magnitude of exothermic absorption from pure CO₂ gas. Activities and gas fugacity coefficients come from the locked Engine. The calculation uses a differential transfer at the printed loading; calorimetric doses are finite. The 313 K point with heat uncertainty ≥10 kJ/mol remains included.

## Fluid and solid boundaries

Each arm solved **78/78** in-domain bubbles at 40, 60, 80, 100, 120 and 130 °C and loadings from 0.05 through 0.65 in 0.05 increments. Total and CO₂ partial pressures rise at every adjacent loading on each isotherm. Each arm refused 13 states at 140 °C and 13 at 150 °C. The blend declaration ends at 403.15 K. This is a correlation-domain boundary with no modeled observation of a physical ceiling.

At 40, 80, 120 and 130 °C and loadings 0.05, 0.35 and 0.65, native searches tested a compressed liquid at the larger of 1 bar and 1.05 times bubble pressure. Each arm completed all 12 searches and all 156 trials, with zero unresolved trials. At 80 °C and 0.65, six starts per arm found a descending split. The minimum TPD/RT was −0.00338, −0.00200 and −0.00228 for C0, C1 and C2 at 194.8, 218.2 and 197.2 kPa. The corresponding trial water/bicarbonate/AMPH⁺ mole fractions were 0.682/0.107/0.098, 0.709/0.098/0.089 and 0.693/0.103/0.095. The eleven other states per arm gave no resolved descent. All trial compositions, pressure, packing fraction and native quantities are retained. The trial compositions are witnesses of instability. Coexisting liquid compositions would require a separate split calculation.

All four solid activities use the existing Fosbøl-anchored dissolution constants at 1 bar. At 26.7 wt% AMP and 12.9 wt% PZ, hexahydrate reaches saturation first at all 14 modeled loadings. As loading rises from zero to 0.65, onset drops from **30.9 to −30.4 °C** for C0, **23.4 to −30.4 °C** for C1 and **30.8 to −32.6 °C** for C2. At 0.35 the respective onsets are 6.9, 4.6 and 6.6 °C. Ice reaches saturation below the hydrate branch. Neither hemihydrate nor anhydrous PZ reached saturation at any of the 18 sampled temperatures per composition from 232 to 395 K. The branch files give signed extrema and bracketed roots for every candidate. The first-solid calculations use the existing freezing-region extrapolation of aqueous reaction coefficients. The candidate set omits carbonated solids. Morlando reports solid formation above loading 0.60 in the NMR sampling discussion. Therefore these four-solid predictions cannot establish a rich-solution safe operating limit. Yi reports fluid equilibria and gives no corresponding solid-saturation calculation.

Morlando Table 8 supplies eight true CESAR1 NMR states at 25 °C. Each arm predicts the six reported species groups using the NMR loading on the solvent composition of that table. The 1 bar liquid approximates atmospheric pressure. Mean absolute mole-fraction deviations for free plus protonated AMP are 0.0075 for all arms. For the PZ monocarbamate plus zwitterion group they are 0.00145, 0.00245 and 0.00064. Compare all 48 values per arm in the NMR files. Hartono 2021 Fig. 19 reproduces Li's **other** blend compositions and supplies no measured CESAR1 speciation table.

## Sources and row accounting

[Source manifest](sources.csv) gives the nine Zotero parent and attachment keys, DOI, exact table locators and full PDF hashes. [Published e-NRTL scores](enrtl.csv) separates pressure basis, reported fit role and panel coverage. Hartono's Table 24 and its prose give slightly different pooled AARDs. The comparisons use the own-work rows in the table. Yi's two-method heat-consistency score measures internal agreement, so the experimental comparison uses the Fig. 7 discussion instead.

| Observation file | Printed basis and retained rows |
|---|---|
| [Hartono 2021 CESAR1](hartono2021.csv) | 43 partial pressures (Table 5), 19 + 60 total pressures (Tables 6, 12), 44 heats (Table 19). Temperature, loading and printed uncertainty accompany each row. |
| [Hartono other blends](hartono2021_other_blends.csv) | 197 total pressures (Tables 9, 10, 11, 13) and 41 heats (Table 18). Combined pressure count is exactly Yi's 276. |
| [Hartono unloaded](hartono2013.csv) and [Fosbøl](fosbol2011.csv) | 36 unloaded ternary vapor/liquid compositions and total pressures; 24 unloaded first-solid observations. |
| [Brúder](bruder2011.csv) and [Tong](tong2013.csv) | All 49 CESAR1 partial pressures, and 99 total pressures at 25/5 and 20/10 wt% AMP/PZ, respectively. All evaluated for every arm. |
| [Li](li2013.csv) | All 78 partial pressures across four tables. Loading converted by (AMP + 2 PZ)/(AMP + PZ). All arms solved 58 and refused 7/8/5 at 140/150/160 °C. Table 5 prints 229 kPa at 20 °C and 0.380 per alkalinity; retained literally. Yi reports 83 points and Morlando 78. Neither full score is a matched comparator to the 58. |
| [Morlando VLE and heat](morlando2025_vle_heat.csv) | 300 rows from Tables 3–5, including 26 zero-loading references and 274 loaded states. Each arm solved 256 and refused 24/20 at 140/150 °C, including reference states. The in-range loaded total-pressure count is 236. The 128 nonblank heats compare to 129 in the e-NRTL paper. Asterisks denote pressure differences unreported due to uncertainty. Morlando's derived partial pressure subtracts the unloaded total pressure. |
| [Morlando NMR](morlando2025_nmr.csv) | Eight CESAR1 compositions, six quantities each, with both reported loading determinations. The diluted solvent is outside this NMR comparison. |

Tong's [Imperial repository PDF](https://hdl.handle.net/10044/1/42908) is byte-identical to the Zotero attachment. The [Morlando experimental repository PDF](https://zenodo.org/records/16992625) used for transcription has SHA-256 b9c4b8e2e3cc7c0aedcd947312231541050b3b24025b99c1dd21ae24805b9ad0. An independent extraction from the differently packaged Zotero copy reproduced all 300 VLE/calorimetry and eight NMR rows. Morlando model Table 5 was checked in the Zotero PDF and in [the journal XML](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12519493/fullTextXML) (SHA-256 28ae6ecede7d198789bdc4a1c31c5481d0c582ad02a980d1473ddc55023a1bd9). The [Yi parameter workbook](https://ars.els-cdn.com/content/image/1-s2.0-S1383586624016630-mmc1.xlsx) contains seven model-parameter sheets (SHA-256 558dabc9b6e74de20fba236d0e0f41d02ad047236e8f4daba6f3ca90709905d9). The [accompanying supplement](https://ars.els-cdn.com/content/image/1-s2.0-S1383586624016630-mmc2.docx) gives binary regression summary tables and figures (SHA-256 fc79232ca8f2539bfaadafa9074ebd3f15d807bfc2f6dee5976731b4b5f6a688). The measured quaternary comparisons use the primary experimental tables.

## Replay and file map

The verified Engine is epcsaft 0.1.2, commit 38fba6d496b64f932c3235359f86fc4ffa7393cf, wheel SHA-256 9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1. From this directory use the repository's locked Python environment. Set OMP_NUM_THREADS and OPENBLAS_NUM_THREADS to 1. Keep simultaneous calculations to three and wrap heavy runs in agent-heavy with an explicit timeout.

1. The retained source CSVs are sufficient to rerun. To regenerate them, run curate.py, other_blends.py extract, bruder_li.py extract, tong.py extract with the Tong PDF path and morlando.py extract with the Zenodo PDF path.
2. Run fit_blend.py for C1 and both C2 starts. Then run evaluate.py, solid_branches.py, other_blends.py, tong.py, bruder_li.py and morlando.py with each arm name as the argument.
3. Run report.py followed by figures.py. Output files named C0_, C1_ and C2_ identify the parameter arm. Suffixes loaded, unloaded, other_blends, morlando, nmr, tong, bruder2011 and li2013 contain measured and calculated quantities. Grid files include every grid request and solved liquid species mole fraction. Stability files contain complete finite searches. SLE files give first onset and all competing affinities. Solid_branches files give each solid's saturation crossings. Each of the three figures has a 240 dpi PNG and a vector PDF in figures/.

The Paper 1 display check completed with exit 0 against the designated Publications checkout (27 tables, 17 figures, 154 records read).
