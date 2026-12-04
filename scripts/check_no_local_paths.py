from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

from project_paths import ROOT, changed_files, names

FORBIDDEN_PATTERNS = (
    re.compile(r"C:[\\/]Users[\\/]", re.IGNORECASE),
    re.compile(r"/[U]sers/[^/\s]+/"),
    re.compile(r"/[h]ome/[^/\s]+/"),
    re.compile(r"Documents[\\/]git[\\/]", re.IGNORECASE),
)
SKIP_SUFFIXES = {
    ".png",
    ".jpg",
    ".jpeg",
    ".gif",
    ".pdf",
    ".ico",
    ".pkl",
    ".pickle",
    ".pyc",
    ".gz",
    ".whl",
    ".zip",
}


def _contains_forbidden_path(value: str) -> bool:
    return any(pattern.search(value) for pattern in FORBIDDEN_PATTERNS)


def _json_strings(value: object) -> list[str]:
    if isinstance(value, str):
        return [value]
    if isinstance(value, list):
        return [text for item in value for text in _json_strings(item)]
    if isinstance(value, dict):
        return [text for item in value.values() for text in _json_strings(item)]
    return []


def scan_file(path: Path) -> list[tuple[int, str]]:
    if path.suffix.lower() in SKIP_SUFFIXES:
        return []
    try:
        data = path.read_bytes()
    except FileNotFoundError:
        return []
    if b"\0" in data:
        return []
    text = data.decode("utf-8", errors="replace")
    violations: list[tuple[int, str]] = []
    for line_number, line in enumerate(text.splitlines(), start=1):
        if _contains_forbidden_path(line):
            violations.append((line_number, line.strip()))
    if path.suffix.lower() == ".json":
        try:
            payload = json.loads(text)
        except json.JSONDecodeError:
            payload = None
        if payload is not None:
            for value in _json_strings(payload):
                if _contains_forbidden_path(value) and not any(value in line for _, line in violations):
                    violations.append((1, value))
    return violations


def main() -> int:
    failures: list[tuple[Path, int, str]] = []
    parser = argparse.ArgumentParser(description="Check portable paths in changed files.")
    parser.add_argument("--all", action="store_true", help="Scan all tracked files.")
    args = parser.parse_args()
    for relative in sorted(names("ls-files", "-z")) if args.all else changed_files():
        path = ROOT / relative
        if path.is_symlink() or not path.is_file():
            continue
        for line_number, line in scan_file(path):
            failures.append((path, line_number, line))
    if failures:
        print("Checked files contain non-portable local paths:")
        for path, line_number, line in failures:
            rel = path.relative_to(ROOT).as_posix()
            print(f"  {rel}:{line_number}: {line}")
        return 1
    print("No non-portable local paths found in checked project files.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
