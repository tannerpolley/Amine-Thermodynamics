"""File selection shared by the repository's change-based checks."""

import os
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def git(*args, check=True):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, check=check)


def names(*args):
    return {Path(os.fsdecode(path)) for path in git(*args).stdout.split(b"\0") if path}


def changed_files():
    base = os.getenv("PROJECT_DIFF_BASE")
    if base:
        # CI passes the pre-push commit or the PR base. Reject inaccessible refs.
        git("rev-parse", "--verify", f"{base}^{{commit}}")
    else:
        branch = git("symbolic-ref", "--short", "-q", "HEAD", check=False).stdout.strip()
        head = git("rev-parse", "HEAD").stdout
        for ref in ("origin/main", "main"):
            merge_base = git("merge-base", "HEAD", ref, check=False)
            if merge_base.returncode == 0 and (branch != b"main" or merge_base.stdout != head):
                base = merge_base.stdout.decode().strip()
                break
        # A checkout without a usable main ref still checks its tip and local edits.
        if base is None:
            base = "HEAD^" if git("rev-parse", "--verify", "HEAD^", check=False).returncode == 0 else "HEAD"
    return sorted(
        names("diff", "--name-only", "-z", "--diff-filter=ACMRT", f"{base}..HEAD")
        | names("diff", "--cached", "--name-only", "-z", "--diff-filter=ACMRT")
        | names("diff", "--name-only", "-z", "--diff-filter=ACMRT")
        | names("ls-files", "-z", "--others", "--exclude-standard")
    )
