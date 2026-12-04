#!/usr/bin/env bash
set -euo pipefail

cd "$(git rev-parse --show-toplevel)"
uv sync --locked --group dev
uv run --locked python -c 'from analyses.amines.wheel import verify; print(verify())'
