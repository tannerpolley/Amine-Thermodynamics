"""Check local links and inline repository paths in the entry-point docs."""

import re
from pathlib import Path
from urllib.parse import unquote, urlsplit

from project_paths import ROOT, git

DOCUMENTS = (
    "AGENTS.md",
    "README.md",
    "analyses/README.md",
    "docs/scientific/CONTEXT.md",
    "docs/scientific/README.md",
    "docs/scientific/DOCUMENT_AUTHORITY_INDEX.md",
    "docs/scientific/writing/STYLE.md",
)
LOCAL_ONLY = ("literature", "upstream", "docs/scientific/latex/builds")
# These references are in the installed PSE plugin's managed protocol.
PSE_REFERENCES = {"references/visualize/slide-decks.md", "references/workflow/retrospective.md"}
LINK = re.compile(r'\]\((?:<([^>]+)>|([^\s)]+))(?:\s+"[^"]*")?\)')
REFERENCE_LINK = re.compile(r"^\s*\[[^\]]+\]:\s+<?([^>\s]+)>?")
CODE = re.compile(r"(?<!`)\`([\w.*][\w./*{}-]*[/][\w./*{}-]*)\`(?!`)")


def resolves(document: Path, target: str, *, link: bool) -> bool:
    url = urlsplit(target)
    if url.scheme or url.netloc or not url.path:
        return True
    if document == ROOT / "AGENTS.md" and target in PSE_REFERENCES and not link:
        return True
    path = Path(unquote(url.path))
    if path.is_absolute():
        return False
    bases = (document.parent,) if link else (ROOT, document.parent)
    for base in bases:
        candidate = (base / path).resolve()
        if not candidate.is_relative_to(ROOT):
            continue
        relative = candidate.relative_to(ROOT)
        if any(relative.is_relative_to(prefix) for prefix in LOCAL_ONLY):
            rel_posix = relative.as_posix()
            candidates = (rel_posix, f"{rel_posix}/") if url.path.endswith("/") or rel_posix in LOCAL_ONLY else (rel_posix,)
            if any(git("check-ignore", "--no-index", "--", item, check=False).returncode == 0 for item in candidates):
                return True
        if candidate.exists() or ("*" in str(relative) and next(ROOT.glob(str(relative)), None)):
            return True
    return False


def main() -> int:
    errors = []
    for name in DOCUMENTS:
        document = ROOT / name
        fenced = False
        for number, line in enumerate(document.read_text().splitlines(), 1):
            if line.lstrip().startswith(("```", "~~~")):
                fenced = not fenced
                continue
            if fenced:
                continue
            links = [a or b for a, b in LINK.findall(line)] + REFERENCE_LINK.findall(line)
            errors.extend(f"{name}:{number}: {target}" for target in links
                          if not resolves(document, target, link=True))
            errors.extend(f"{name}:{number}: {target}" for target in CODE.findall(line)
                          if not resolves(document, target, link=False))
    print("\n".join(errors) if errors else f"Repository paths resolve in {len(DOCUMENTS)} entry-point documents.")
    return int(bool(errors))


if __name__ == "__main__":
    raise SystemExit(main())
