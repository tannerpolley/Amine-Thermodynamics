"""Report development vocabulary and locators in active manuscript sources."""

import argparse
import json
import re
from fnmatch import fnmatchcase
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONTEXT = ROOT / "docs/scientific/CONTEXT.md"
LATEX = ROOT / "docs/scientific/latex"
PATTERNS = {
    "development-label": re.compile(r"\b(?:[FA][0-9]|M[0-5])\b|\bPAS['’′]"),
    "issue-reference": re.compile(r"(?<!\w)#\s*\d+\b"),
    "commit-or-hash": re.compile(
        r"\b(?:[a-f0-9]{40}|[a-f0-9]{64}|(?=[a-f0-9]*[a-f])(?=[a-f0-9]*\d)[a-f0-9]{7,12})\b"
        r"|\bcommit[ \t]+[a-f0-9]{7,39}\b",
        re.I,
    ),
    "local-path": re.compile(r"(?:/[h]ome/|[A-Z]:[\\/]|(?<![\w/])(?:docs|analyses)/)[^\s{}]+"),
}
COMMENT = re.compile(r"(?<!\\)%.*")
MACRO_PARAMETERS = re.compile(r"(?<!\\)#\d")


def prose_rules(context):
    section = context.split("## Prose avoid rules", 1)[1].split("\n## ", 1)[0]
    for line in section.splitlines():
        if not line.startswith("|"):
            continue
        avoid, _, _, scope, exceptions, _ = (part.strip() for part in line.strip().strip("|").split("|"))
        if avoid in {"Avoid", "---"}:
            continue
        yield (
            re.compile(r"(?<!\w)" + re.escape(avoid) + r"(?!\w)", re.I),
            [glob.strip() for glob in scope.split(";")],
            [phrase.strip() for phrase in exceptions.split(";") if phrase.strip()],
        )


def scan(path, content, rules):
    findings = []
    for number, raw in enumerate(content.splitlines(), 1):
        line = COMMENT.sub("", raw) if path.endswith(".tex") else raw
        # TeX macro arguments (single digits) have no issue meaning inside definitions.
        if re.match(r"\s*\\(?:newcommand|renewcommand|providecommand|newcolumntype|(?:g|e|x)?def)\b", line):
            line = MACRO_PARAMETERS.sub("", line)
        for category, pattern in PATTERNS.items():
            findings.extend(dict(path=path, line=number, rule=category, text=m[0]) for m in pattern.finditer(line))
        for pattern, scopes, exceptions in rules:
            if any(fnmatchcase(path, scope) for scope in scopes):
                visible = line
                for phrase in exceptions:
                    visible = visible.replace(phrase, " ")
                findings.extend(dict(path=path, line=number, rule="avoid-phrase", text=m[0])
                                for m in pattern.finditer(visible))
    return findings


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--strict", action="store_true", help="Fail when the report contains findings.")
    args = parser.parse_args()
    rules = list(prose_rules(CONTEXT.read_text()))
    paths = sorted(p for glob in ("main.tex", "supplement.tex", "sections/*.tex", "tables/*.tex", "submission/*")
                   for p in LATEX.glob(glob) if p.is_file() and p.suffix in {".tex", ".md", ".txt"})
    findings = [item for p in paths for item in scan(p.relative_to(ROOT).as_posix(), p.read_text(), rules)]
    print(json.dumps(dict(files=len(paths), findings=findings), indent=2))
    return int(args.strict and bool(findings))


if __name__ == "__main__":
    raise SystemExit(main())
