## Change and impact

-

## Issue

- Use `Closes #N` when the change meets the issue's acceptance criteria. Use
  `Refs #N` for partial work.
- After merge, update the issue's current state and remaining criteria and
  remove any work-claim or review labels.

## Verification

- [ ] `uv run --locked python scripts/validate_project.py quick` (changed-file
  limits, path checks, data inventory, Ruff, and root tests)
- [ ] `uv run --locked pytest -q mea_enrtl/tests`
- When analysis changes affect published displays, report parity against the
  Publications revision checked with `displays --check --latex-root PATH`.
- For Engine-dependent work, record the wheel SHA-256 and any material limits.
