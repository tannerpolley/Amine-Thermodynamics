# Stage 0. H₂S solubility in aqueous MDEA on frozen Fit A

**No-Go for the frozen transfer in #453.** The 20 reactive bubble-point calculations give a total-pressure ARD of **222.7%**. The measured totals place the H₂S partial-pressure ARD at **at least 209.0%**, above the **45.0%** gate. At 19 of 20 points the predicted H₂S partial pressure already exceeds the measured total pressure. The high-loading temperature sweep also identifies a vapor-branch refusal and a pressure reversal. [Issue #453](https://github.com/tannerpolley/Amine-Thermodynamics/issues/453)

## Experimental comparison

Kuranov and Kamps report total equilibrium pressure in Table 3. The retained measurements are 10 × pressure in MPa and convert to Pa by multiplying the tabulated value by 10⁵. The analytical solute molalities use kg water. The exact H₂S series stocks are 1.9288 and 8.001 mol MDEA/kg water, equivalent to unloaded MDEA mass fractions 0.1869 and 0.4881. Kuranov's low-MDEA H₂S stock is the left block on p. 1961. Kamps's H₂S stock is on p. 697 of the 2001 journal issue, published online in December 2000. The selected points span 0.499–1.934 and 0.153–1.428 mol H₂S/mol MDEA, respectively, across four and three isotherms. The CSV preserves measured temperatures and source precision. [Kuranov Table 3](https://doi.org/10.1021/ie950538r) · [Kamps Table 3](https://doi.org/10.1021/ie000441r)

The observable used for ARD is bubble pressure on both sides of the comparison, with ARD = 100 × mean(|1 − Pᵖʳᵉᵈ/Pᵉˣᵖ|). Cleeton also compares these sources on total pressure in Table 3 and Fig. 12. Exact H₂S partial-pressure ARD is unavailable on all 20 rows. Since 0 < pᵉˣᵖ(H₂S) ≤ Pᵉˣᵖ, the per-row partial-pressure relative error is bounded below by max(0, pᵖʳᵉᵈ(H₂S)/Pᵉˣᵖ − 1). Averaging that bound on the same rows suffices to reject the partial-pressure gate. Jou 1982 Tables I–III independently give H₂S partial pressures at differently prepared stocks on a molarity basis. The Kuranov and Kamps partial-pressure targets remain unavailable. [Bülow Eq. 28](https://doi.org/10.1021/acs.iecr.1c00176) · [Cleeton Table 3 and Fig. 12](https://doi.org/10.1016/j.fluid.2019.112453) · [Jou Tables I–III](https://doi.org/10.1021/i200019a001)

| Source | Nominal T (K) | Rows passed | Total-pressure ARD (%) | H₂S partial-pressure ARD lower bound (%) |
| --- | ---: | ---: | ---: | ---: |
| Kuranov | 313 | 3 | 120.1 | 118.5 |
| Kuranov | 333 | 2 | 208.4 | 202.5 |
| Kuranov | 373 | 2 | 281.3 | 257.5 |
| Kuranov | 393 | 3 | 184.7 | 160.4 |
| **Kuranov overall** | | **10** | **189.4** | **175.6** |
| Kamps | 313 | 3 | 181.5 | 176.7 |
| Kamps | 353 | 3 | 341.3 | 334.4 |
| Kamps | 393 | 4 | 247.8 | 222.3 |
| **Kamps overall** | | **10** | **256.0** | **242.3** |
| **Pooled** | | **20** | **222.7** | **209.0** |

Pooled by nominal temperature, total-pressure ARDs at 313, 333, 353, 373 and 393 K are 150.8%, 208.4%, 341.3%, 281.3% and 220.7%, respectively. The 45.0% decision threshold comes from Wangler's Table 12 report of the six-parameter Kamps correlation on a broader cohort of 105 points. It is the project gate for this probe. [Wangler Table 12](https://doi.org/10.1016/j.fluid.2017.12.033)

## Declaration and source basis

The declaration takes H₂O, MDEA, MDEAH⁺, H₃O⁺ and OH⁻ and their active interactions from the frozen Fit A endpoint. It uses the endpoint's R1 and MDEA dissociation, the reverse of protonation, and adds H₂S + H₂O ⇌ H₃O⁺ + HS⁻. The liquid holds 1 kg of initial water and all retained analytical solute. The vapor contains H₂O, MDEA and H₂S, and is pinned at zero amount for the bubble calculation. Predicted partial pressure is y(H₂S) × P. The EOS and reference conversions run on the hash-verified Engine 0.1.2 wheel at commit `38fba6d4`. There are zero fitted parameters in this probe.

Wangler Eqs. 18–21 and Table 2 give the H₂S first dissociation law on the rational mole-fraction scale. Its pure-water standard has unit water activity, so writing H₃O⁺ with explicit reactant water preserves the source constant at the standard state. The state-specific water activity enters the Engine quotient. With one net mole of solute produced, the dilute conversion is Kₓ = Kₘ × (Mwater m°), where m° = 1 mol/kg. The baseline passes the raw mole-fraction law at the frozen reference pressure of 100 kPa. The equivalent molality declaration reproduces the pressures at the calculation's working precision. [Wangler Eqs. 18–21 and Table 2](https://doi.org/10.1016/j.fluid.2017.12.033)

Wangler Tables 4–7 supply the new parameters. The H₂S–MDEA and water–H₂S dispersion corrections are zero as printed. The water–HS⁻ law comes from Na₂S freezing- and boiling-point measurements in Wangler's Debye–Hückel-only formulation. Table 5 prints σ, u/k and charge for HS⁻. The baseline infers segment count 1.6686 from the stated transfer from H₂S and the description of HS⁻ as nonspherical. The Engine's explicit salt packing rule gives d_pack = 2.670712 Å and d_DH = d_Born = 3.0349 Å. Explicit packing uses the Engine ion branch with same-sign dispersion excluded, so this projection changes both the charging and packing conventions of the original HS⁻ model. Fit A's existing species retain their individual fitted or fixed diameters. The Engine's density–temperature permittivity law needs neutral-solute entries, so H₂S uses the incumbent dissolved-gas convention with a near-zero dielectric increment. Other unsourced new dispersion interactions use zero, and CH₄ is retained in the transcription for source cross-check only. [Wangler Secs. 3 and 6.1](https://doi.org/10.1016/j.fluid.2017.12.033)

Wangler and Bülow include only H₂S and HS⁻. Cleeton includes S²⁻ explicitly in R.6 and the sulfur and charge balances. Its 313 K, 50 wt% MDEA speciation plot shows S²⁻ below about 10⁻⁹ in mole fraction. The probe follows the Wangler/Bülow species list. The listed Kuranov and Kamps values are analytical total dissolved sulfide. The effect of omitting S²⁻ remains unquantified across the probe. [Wangler Scheme 1](https://doi.org/10.1016/j.fluid.2017.12.033) · [Cleeton R.6 and Fig. 11](https://doi.org/10.1016/j.fluid.2019.112453) · [Bülow Eqs. 1–5 and Table 2](https://doi.org/10.1021/acs.iecr.1c00176)

The [source and parameter record](sources_and_parameters.json) gives the Zotero parent and PDF attachment keys, checked PDF hashes, source locators, and the verified hashes of the two Engine packets. The indexed Wangler, Cleeton and Bülow Markdown copies matched their current Zotero siblings byte for byte. The PDF pages were checked directly for the reaction law, pressure observable, data columns and binary coefficients. The Nasrifar packet agrees exactly with Wangler for neutral H₂S and CH₄, and the Gross–Sadowski packet independently confirms CH₄.

## Numerical evidence and diagnosis

The baseline returned **69 passed, 0 missed, 1 unavailable** across 20 experimental rows and 50 sweep states. Engine-admitted states met its requested residual tolerance, with sulfur, amine and charge balances closed at working precision on the one-kg-water basis. The grid spans 313.15–393.15 K and 0.2–1.4 mol H₂S/mol MDEA at both stock concentrations. Loading steps gave 39 increases and one unavailable comparison. Temperature steps gave 38 increases and two unavailable comparisons.

The unavailable state is the 8.001 mol/kg stock at 373.15 K and loading 1.4. A loading continuation at 373.15 K admitted a dilute-connected vapor root up to loading 1.30, at 8.59 MPa total pressure. At 1.35 the alternate initial point satisfied the algebraic rows but the Engine refused the vapor root. At 1.40, warm-starting from the 388.15 and 393.15 K states produced the same refusal. The stable root found by the finite search was about 18,420 mol/m³, beyond a negative pressure-density slope sampled around 11,330 mol/m³. The low-density initialization stalled with a scaled residual of 0.027. These two outcomes distinguish vapor-branch admission from an ordinary tolerance miss. The additional admitted states at 388.15 and 393.15 K both connect to dilute vapor at their respective vapor compositions. Their H₂S partial pressures decrease from 11.64 to 11.21 MPa at fixed loading 1.4, a 0.43 MPa reversal. Their total pressures exceed the inherited 10 MPa candidate-domain limit. The sweep is a bubble-branch calculation, with global reactive phase stability undecided. The experimental error bound alone settles the gate.

The equivalent standard-state calculation and the HS⁻ perturbations each solved all 20 experimental rows. No parameter was estimated in these runs.

| Diagnostic | Median liquid sulfur as HS⁻ (%) | Total-pressure ARD (%) | H₂S partial-pressure ARD lower bound (%) |
| --- | ---: | ---: | ---: |
| Baseline | 49.2 | 222.7 | 209.0 |
| Algebraically equivalent molality law | 49.2 | 222.7 | 209.0 |
| Set water–HS⁻ kᵢⱼ to zero | 47.7 | 223.8 | 211.0 |
| Halve HS⁻ Born diameter at fixed packing and DH diameters | 45.5 | 253.0 | 239.7 |
| Set HS⁻ segment count to 1 at fixed diameters and kᵢⱼ | 51.4 | 196.2 | 183.1 |

The reference-scale check rules out a mole-fraction versus molality offset as the explanation. A smaller Born diameter increases the pressure error while reducing the median sulfide fraction. A unit segment count increases that fraction and reduces the partial-pressure ARD lower bound to 183.1%. Dropping the water–HS⁻ law moves individual pressures by up to 73% and raises the total-pressure ARD by 1.1 percentage points. These responses locate a material sensitivity in how the transferred ionic terms partition dissolved sulfur between HS⁻ and volatile H₂S on the frozen MDEA model. They leave the contributions of the frozen amine environment and the physical H₂S affinity unresolved. Speciation and replacement parameters remain unidentified by the pressure measurements.

## Reproduction

From the repository root, run

```bash
AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1 uv run --locked python analyses/amines/results/prototype/sour-gas-stage0/run.py
AGENT_HEAVY_CORES=3 OMP_NUM_THREADS=1 uv run --locked pytest -q
```

[results.csv](results.csv) retains the row outcomes, signed errors, pressure bounds, speciation, convergence evidence, and Engine domain warnings. [summary.json](summary.json) has the gate verdict, score breakdown, convergence counts and monotonicity comparisons. [kuranov_1996_kamps_2001_probe.csv](kuranov_1996_kamps_2001_probe.csv) identifies the experimental data and PDF locators. The test suite completed with 96 tests and 17 subtests passing.
