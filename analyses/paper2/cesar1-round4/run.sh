#!/usr/bin/env bash
# Run from the repository root with the locked environment already synced.
set -euo pipefail
export PYTHONPATH=.:src OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 AGENT_HEAVY_CORES=3
export CESAR_STUDY="$(dirname "$0")"
run_stage() {
    local stage="$1"
    shift
    agent-heavy uv run --no-sync python "$CESAR_STUDY/$stage.py" "$@"
}
fit_start() {
    agent-heavy uv run --no-sync python -W ignore "$CESAR_STUDY/calibration.py" "$@"
}
export -f run_stage fit_start
fit_start solids
printf '%s\n' 'C4-heat 0' 'C5-dicarb 0' 'C4-heat 1' 'C5-dicarb 1' |
    xargs -P3 -n2 bash -c 'fit_start "$@"' worker
run_stage calibration select
printf '%s\n' C0 C4-heat C5-dicarb | xargs -P3 -n1 bash -c 'run_stage run "$1"' worker
printf '%s\n' C4-heat C5-dicarb |
    xargs -P2 -n1 bash -c 'run_stage uncertainty "$1" && run_stage replay "$1"' worker
run_stage report
