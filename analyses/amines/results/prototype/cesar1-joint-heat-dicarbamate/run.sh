#!/usr/bin/env bash
# Run from the repository root. Each subprocess uses one BLAS/OMP thread.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 AGENT_HEAVY_CORES=3
export CESAR_STUDY="$(dirname "$0")"
run_task() {
    agent-heavy timeout 3h uv run --locked python "$CESAR_STUDY/$1.py" "$2" "$3"
}
export -f run_task
for arm in C4-heat C5-dicarb; do
    for start in 0 1; do echo "$arm $start"; done
done | xargs -n2 -P3 bash -c 'run_task joint "$0" "$1"'
for arm in C4-heat C5-dicarb; do run_task replay "$arm" select; done
for arm in C4-heat C5-dicarb; do
    for group in grid pressures morlando extended; do echo "$arm $group"; done
done | xargs -n2 -P3 bash -c 'run_task replay "$0" "$1"'
printf '%s\n' C4-heat C5-dicarb | xargs -n1 -P2 bash -c 'run_task replay "$0" solids'
for arm in C0 C3 C4; do run_task replay "$arm" prior-extended; done
uv run --locked python "$CESAR_STUDY/report.py"
