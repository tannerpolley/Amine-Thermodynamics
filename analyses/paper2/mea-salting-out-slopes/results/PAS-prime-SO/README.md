# PAS′-SO qualification

The fixed #463 S2-B endpoint supports standalone aqueous MEA inputs for the
finite-rate film and B31B column tests described in [#482]. The results use
the locked ePC-SAFT 0.2.2 wheel from merged Engine commit `a8a8c44f`.
The [verification receipt](verification.json) binds the endpoint, calculations,
and four column files by SHA-256.

| Check | Coverage | Result |
| --- | ---: | --- |
| Reactive bubble envelope | 360 of 360 admitted | Maximum residual 8.32 × 10⁻¹³. All 330 loading pairs and 324 temperature pairs retained increasing CO₂ pressure. All 324 temperature pairs retained increasing system enthalpy. |
| Process requests at 403.15 K | 36 | R2 domain refusal |
| Objective replay | 417 native and 52 physical Henry rows | Total half-sum-squares 201.0342988277341. The retained total differs by 3.57 × 10⁻¹¹. |
| Grid, measured, census and extension finite TPD | 3,327 protocol requests, 3,020 unique physical conditions | Zero resolved descents and zero undecided |
| Measured completion | 321 | Zero resolved descents and zero undecided. All 321 parents reproduced exactly. |
| Extension requests at 403.15 K | 72 | R2 domain refusal |

The exact unique count uses the evaluated temperature, ordered feed amounts and
pressure. The dense grid and extension overlap at 240 conditions, and the
measured requests contain 67 repeated conditions. The measured completion
pass reruns the native search and reuses supplied-trial counts only when the
parent is reproduced. Native and supplied TPD evaluations dominate runtime.
Prepared trial reuse and verified parent reuse preserve every protocol request.

The tested process window spans 303.15–393.15 K, 25, 30 and 35 wt% unloaded
MEA, and 0.05–0.60 mol CO₂/mol analytical MEA. R4 and R5 source
characterization ends at 323.15 K. The finite trial searches apply to the
recorded conditions. The ultra-rich Jou branch probes include pressures above
the candidate model's 10 MPa window and concern separate, out-of-envelope
conditions. At 298.15 K all three paths reach a loading fold at 6.6545 MPa.
At 313.15 K all three reach a vapor-kind refusal at 11.5573 MPa. The
313.15 K, 1.132 mol/mol case reproduced the archived TPD/RT of −0.08685
at its exact 11.7884 MPa probe. A lower-Gibbs dense split continued from
the closed 12 MPa split to the archived pressure with residual
5.77 × 10⁻¹³. The ledger retains the direct-start failure and the seeded
closure.

The [column readback](column-readback.json) records the Engine
and Column loader checks and the source revision used. Both loaders reproduce
a total bubble pressure of 93,486.2223 Pa and a CO₂ partial pressure of
4,595.0193 Pa at 373.15 K, 30 wt% unloaded MEA and 0.25 mol/mol loading.
The Column reacting liquid closes at 393.15 K and 180 kPa with finite
calorics, and the solve at 393.150001 K returns an R2 domain refusal.

From the repository root, run the qualification stages with the verified
locked wheel. Set the worker cap to two while a single-worker fit runs
alongside qualification.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 AGENT_HEAVY_CORES=2
module=analyses.paper2.mea-salting-out-slopes.qualify
out=.pse-runs/mea-salting-out-slopes/pas-so-replay
agent-heavy -- timeout 180 uv run --no-sync python -m "$module" pilot --output "$out"
agent-heavy -- timeout 240 uv run --no-sync python -m "$module" process --output "$out"
agent-heavy -- timeout 900 uv run --no-sync python -m "$module" full --output "$out"
agent-heavy -- timeout 150 uv run --no-sync python -m "$module" measured-completion --output "$out"
agent-heavy -- timeout 180 uv run --no-sync python -m "$module" replay --output "$out"
for i in 1 2 3 4 5 6; do
    agent-heavy -- timeout 420 uv run --no-sync python -m "$module" jou --case "$i" --output "$out"
done
```

Use `handoff export --results <ledger-directory> --column <column-checkout>`
with the Column dependencies available to the locked Engine environment.
The exact consumer revision and environment appear in the readback receipt.
Use `handoff verify --results <ledger-directory>` to verify hashes and
repeat the Engine replay from the three numerical payloads.

[#482]: https://github.com/tannerpolley/Amine-Thermodynamics/issues/482
