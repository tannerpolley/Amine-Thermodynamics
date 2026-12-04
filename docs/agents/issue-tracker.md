# Issue Tracker

GitHub Issues in `tannerpolley/Amine-Thermodynamics` are authoritative for
current work. Read existing issues, dependencies, pull requests, and repository
evidence before publishing or changing tracker state.

## Project Truss contracts

A governed root specification uses:

1. Problem Statement
2. Solution
3. User Stories
4. Implementation Decisions
5. Testing Decisions
6. Out of Scope
7. Further Notes

An executable leaf uses:

1. Parent
2. What to build
3. Acceptance criteria
4. Blocked by

Use native GitHub parent/sub-issue and blocked-by relationships when
available. One mergeable implementation unit should be one leaf. GitHub
becomes authoritative immediately after publication; do not create a second
local lifecycle ledger.

Every issue belongs to a milestone. Create issues with `--milestone`, choosing
from 03 - Ionic Regression, 04 - Manuscript Submission, Extension - Other
Amines and Tooling - Project Infrastructure (add a milestone only for a new
workstream). `.github/workflows/issue-milestone.yml` assigns a title-keyword
fallback when an issue is opened, reopened or demilestoned without one;
correct a wrong fallback by hand.

Preserve existing labels. Do not infer lifecycle state from legacy
`status:*` labels: derive readiness from the issue contract, dependencies,
claims, pull requests, CI, and verification evidence.

## Repository ownership

Amine-Thermodynamics owns application chemistry, datasets, target construction,
parameter-evidence records, validation artifacts, and manuscript claims. The
Provider owns EOS evaluation, typed parameter and applicability schemas, and
derivatives. Equilibrium owns reaction/balance constraints, Ipopt execution,
and equilibrium certificates. Regression owns parameter optimization.

For each Engine issue this repository depends on, apply
`needed-by:amine-thermodynamics`. Add `priority:high` while it blocks current
amine work, document why in an issue comment, and remove the labels when the
need ends. The Engine roadmap tooling owns its `work:*` and `status:*` labels.
Owner direction, 2026-10-13.
