# MEA salting-out slopes and column handoff

[#482] qualifies the frozen PAS′-SO (S2-B) endpoint for standalone aqueous MEA
column tests and asks whether adding reciprocal-temperature dispersion
interactions improves on that endpoint.

- **Engine qualification.** The [wheel comparison and replay results](results/wheel-qualification-a8a8c44f/qualification.json)
  qualifies the locked ePC-SAFT 0.2.2 wheel from merged Engine commit `a8a8c44f`.
  Across 60 single-amine duty terms, the largest absolute difference was
  3.67 × 10⁻¹³ GJ/t. All 15 cases agree at 0.001 GJ/t and all 35 TPD
  classifications agree. The historical four-ULP gate was missed. The
  [slope probes](results/wheel-qualification-a8a8c44f/slopes.json) check isothermal
  equivalence, caloric derivatives and reaction-referenced system enthalpy.
- **PAS′-SO handoff.** The [qualification](results/PAS-prime-SO/README.md) covers
  360 admitted reactive bubble states from 303.15–393.15 K at 25–35 wt%
  unloaded MEA and 0.05–0.60 mol CO₂/mol analytical MEA. Finite tangent-plane
  distance (TPD) searches found zero resolved descents and zero undecided
  results across 3,327 protocol requests at 3,020 distinct physical conditions.
  The [four-file bundle](results/PAS-prime-SO/column-inputs/) binds parameters,
  reactions, ideal-gas thermochemistry and provenance. Its
  [verification results](results/PAS-prime-SO/verification.json) bind the
  qualification and the column readback.
- **Slope ablation.** Three arms added a slope on MEACOO⁻–H₂O, CO₂–MEAH⁺, or both,
  with each slope bounded to ±225 K about the 313.15 K reference. All three
  lowered the replay objective and cleared their 126-condition TPD screen.
  Each introduced a new bound pin and missed at least one cohort gate.
  No arm met [strict dominance](results/ablation/strict-dominance.json),
  so PAS′-SO is the sole handoff. The [comparison](results/ablation/comparison.csv)
  reports coverage and error by cohort.

The qualification supports thermodynamic inputs for finite-rate film and B31B
column tests within the sampled window. It establishes finite-search coverage.
R4 and R5 source characterization ends at 323.15 K. The ultra-rich Jou
continuation probes concern separate out-of-envelope conditions. The ablation
conclusion applies to the declared fits, bounds and comparison gates.

## Reproduction

From the repository root on the locked Linux x86-64 wheel, install the
environment, rerun the Slice 0 probes into scratch, and verify the retained
bundle. The [qualification instructions](results/PAS-prime-SO/README.md)
give the full envelope, TPD, Jou and column export commands.

```bash
uv sync --locked --group dev
study=analyses/paper2/mea-salting-out-slopes
out=.pse-runs/mea-salting-out-slopes/wheel-replay
mkdir -p "$out"
uv run --locked python -m analyses.paper2.mea-salting-out-slopes.verify_slopes --output "$out/slopes.json"
uv run --locked python -m analyses.paper2.packet-and-salting-out.replay_duties \
    --output "$out/duty_replay.json" --max-abs-tol 1e-12
uv run --locked python -m analyses.paper2.mea-salting-out-slopes.handoff verify \
    --results "$study/results/PAS-prime-SO"
```

Run the ablation in a disposable checkout because selection and comparison
write to the study's results directory. Run the starts one at a time.

```bash
uv sync --locked --group dev
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 AGENT_HEAVY_CORES=1
module=analyses.paper2.mea-salting-out-slopes.ablation
agent-heavy -- uv run --locked python -m "$module" derivatives
agent-heavy -- uv run --locked python -m "$module" fit PAS-prime-SO
for arm in S2-T-carb S2-T-co2ion S2-T-both; do
    for start in 0 1 2; do
        agent-heavy -- uv run --locked python -m "$module" fit "$arm" --start "$start"
    done
    uv run --locked python -m "$module" select "$arm"
done
for arm in PAS-prime-SO S2-T-carb S2-T-co2ion S2-T-both; do
    agent-heavy -- uv run --locked python -m "$module" assess "$arm"
    agent-heavy -- uv run --locked python -m "$module" tpd "$arm"
done
for case in 0 1 2 3 4 5; do
    agent-heavy -- uv run --locked python -m "$module" jou S2-T-both --case "$case"
done
uv run --locked python -m "$module" compare
```

[#482]: https://github.com/tannerpolley/Amine-Thermodynamics/issues/482
