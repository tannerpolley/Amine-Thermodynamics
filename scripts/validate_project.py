from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

import check_analysis_authority
from project_paths import ROOT, changed_files, git

PY = sys.executable
RUFF = str(Path(PY).with_name("ruff"))
MAX_TRACKED_JSON_BYTES = 100 * 1024
MAX_TRACKED_JSON_LINES = 3_000
MAX_TRACKED_TEXT_BYTES = 1024 * 1024
MAX_TRACKED_FILE_BYTES = 5 * 1024 * 1024
TEXT_SUFFIXES = {".bib", ".csv", ".md", ".py", ".svg", ".tex", ".toml", ".tsv", ".txt", ".yaml", ".yml"}

STRUCTURAL_COMMANDS = [
    [PY, "scripts/doctor.py"],
    [PY, "scripts/check_no_local_paths.py"],
    [PY, "scripts/check_doc_paths.py"],
    [PY, "scripts/validate_mea_data_library.py"],
]


def run(command: list[str]) -> int:
    print("\n$ " + " ".join(command), flush=True)
    return subprocess.run(command, cwd=ROOT).returncode


def tracked_size_problem(path: Path) -> str | None:
    byte_count = path.stat().st_size
    if path.suffix == ".json" and byte_count > MAX_TRACKED_JSON_BYTES:
        return f"{byte_count} bytes > {MAX_TRACKED_JSON_BYTES}"
    if path.suffix == ".json":
        with path.open("rb") as stream:
            line_count = sum(1 for _ in stream)
        if line_count > MAX_TRACKED_JSON_LINES:
            return f"{line_count} lines > {MAX_TRACKED_JSON_LINES}"
    if path.suffix.lower() in TEXT_SUFFIXES and byte_count > MAX_TRACKED_TEXT_BYTES:
        return f"{byte_count} bytes > {MAX_TRACKED_TEXT_BYTES}"
    if byte_count > MAX_TRACKED_FILE_BYTES:
        return f"{byte_count} bytes > {MAX_TRACKED_FILE_BYTES}"
    return None


def verify_tracked_file_size() -> int:
    oversized: list[str] = []
    for relative in changed_files():
        if relative.is_relative_to("build/engine-wheels") and (
            relative.name == "wheel.sha256" or relative.name.endswith((".whl", ".whl.sha256"))
        ):
            continue
        path = ROOT / relative
        if not path.is_file():
            continue
        if problem := tracked_size_problem(path):
            oversized.append(f"{relative}: {problem}")
    if oversized:
        print("Oversized changed files:")
        for problem in oversized:
            print(f"  {problem}")
        print("Remove generated files; compact or split durable evidence.")
        return 1
    print("Changed-file size contract passed.")
    return 0


def main_merge_base() -> str | None:
    branch = git("symbolic-ref", "--short", "-q", "HEAD", check=False).stdout.strip()
    head = git("rev-parse", "HEAD", check=False).stdout
    for ref in ("origin/main", "main"):
        merge_base = git("merge-base", "HEAD", ref, check=False)
        if merge_base.returncode == 0 and (branch != b"main" or merge_base.stdout != head):
            return merge_base.stdout.decode().strip()
    return None


def verify_analysis_authority(staged: bool, base_ref: str | None) -> int:
    report = check_analysis_authority.validate_repository(ROOT, staged=staged, base_ref=base_ref)
    for finding in report["findings"]:
        print(f"error: {finding['path']}: {finding['message']}")
    if not report["ok"]:
        return 1

    state = "enrolled" if report["enrolled"] else "unenrolled"
    freeze = ""
    if report["has_legacy_roots"] and not report["legacy_freeze_checked"]:
        freeze = " (legacy freeze unchecked; pass --base-ref or --staged)"
    print(f"Analysis authority check passed ({state}, {report['mode']} tree){freeze}.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Validate the Amine-Thermodynamics project layout and analysis artifacts.")
    parser.add_argument("mode", nargs="?", default="structure", choices=["structure", "quick"],
                        help="Check structure (default) or add lint and tests (quick).")
    parser.add_argument("--latex-root", type=Path, help="Also run display parity against this Publications directory.")
    parser.add_argument("--staged", action="store_true", help="Check analysis authority against the Git index.")
    parser.add_argument("--base-ref", help="Compare analysis authority against the merge base with this Git ref.")
    args = parser.parse_args()

    commands = list(STRUCTURAL_COMMANDS)
    if args.mode != "structure":
        commands.extend([
            [RUFF, "check", "src", "scripts", "analyses", "tests"],
            [PY, "-m", "pytest", "-q", "--ignore=upstream"],
        ])
    if args.latex_root is not None:
        commands.append([PY, "-m", "analyses.amines.displays", "--check", "--latex-root", str(args.latex_root.resolve())])
    diff_base = os.getenv("PROJECT_DIFF_BASE")
    try:
        if diff_base and git("rev-parse", "--verify", "--end-of-options", f"{diff_base}^{{commit}}",
                             check=False).returncode:
            # The size check also consumes this CI hint and requires an accessible commit.
            del os.environ["PROJECT_DIFF_BASE"]
        base_ref = args.base_ref
        if base_ref is None and not args.staged:
            base_ref = os.getenv("PROJECT_DIFF_BASE") or main_merge_base()
        status = max(verify_analysis_authority(args.staged, base_ref), verify_tracked_file_size())
    except (OSError, RuntimeError, subprocess.CalledProcessError) as exc:
        print(f"validate_project: {exc}", file=sys.stderr)
        return 2
    finally:
        if diff_base is not None:
            os.environ["PROJECT_DIFF_BASE"] = diff_base
    if status:
        return status
    for command in commands:
        status = max(status, run(command))
        if status:
            return status
    return status


if __name__ == "__main__":
    raise SystemExit(main())
