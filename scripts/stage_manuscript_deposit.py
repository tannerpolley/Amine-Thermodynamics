"""Stage and check the manuscript sources, wheels and declared analysis inputs."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from analyses.amines.wheel import ROOT, locked_archive
from check_private_source import path_is_blocked, scan

# Keep the archive's LaTeX layout for readers of earlier deposits.
LATEX = Path("docs/scientific/latex")
NUMBER_SOURCES = Path("tables/number-sources.json")
DEFAULT_MANUSCRIPT = ROOT.parent / "Publications/papers/amine-thermodynamics"
SUBMISSION = Path("submission_metadata.yml")
PUBLISHED_LINE_HASH = "248491963d1ff382cd0ce4c72665e02d099d27b575caed9e9fe920c63e68d507"
HISTORICAL_TAG = "fpe-submitted-2026-11-30"
ARCHIVE_REF = "archive/mea_parameter_bundle/pre-480-retirement"


def manuscript_revision(root):
    if not (root / SUBMISSION).is_file():
        raise ValueError(f"Set --manuscript-root to a Publications/papers/amine-thermodynamics checkout "
                         f"containing {SUBMISSION}. For the submitted version, use the tools at {HISTORICAL_TAG}.")
    subprocess.run(["git", "ls-files", "--error-unmatch", "--", str(SUBMISSION)],
                   cwd=root, check=True, capture_output=True)
    return clean_revision(root)


def clean_revision(root):
    if subprocess.run(["git", "diff", "--quiet", "HEAD", "--", "."], cwd=root).returncode:
        raise ValueError(f"Deposit inputs must be checked out at a clean Git revision: {root}")
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()


def published_reference_line(path, line):
    return path == b"references.bib" and sha256(line).hexdigest() == PUBLISHED_LINE_HASH


def write_json(path, payload):
    path.write_text(json.dumps(payload, indent=2) + "\n")


def engine_wheels(manuscript_root):
    wheel, expected = locked_archive()
    wheels = {wheel.relative_to(ROOT): expected.removeprefix("sha256:")}
    text = (manuscript_root / SUBMISSION).read_text()
    engines = text.split("\nengines:\n")[1].split("\nparameter_records:")[0]
    declarations = re.findall(
        r"^    version: (\S+)\n    engine_commit: ([a-f0-9]{40})\n"
        r"    engine_wheel_sha256: ([a-f0-9]{64})$", engines, re.MULTILINE,
    )
    if not declarations or len(declarations) != engines.count("  - scope:"):
        raise ValueError("Could not read submission Engine wheel declarations")
    for version, commit, digest in declarations:
        directory = Path("build/engine-wheels") / f"main-{commit}"
        matches = list((ROOT / directory).glob(f"epcsaft-{version}-*.whl"))
        if len(matches) != 1:
            raise ValueError(f"Expected one Engine {version} wheel in {directory}")
        path = directory / matches[0].name
        if path in wheels and wheels[path] != digest:
            raise ValueError(f"Submission and uv.lock wheel hashes differ: {path}")
        wheels[path] = digest
    return wheels


def archive_bytes(root, path):
    name = path.as_posix()
    entry = subprocess.check_output(
        ["git", "--literal-pathspecs", "ls-tree", "--full-tree", "-z", ARCHIVE_REF, "--", name], cwd=root,
    )
    if not entry:
        raise FileNotFoundError(path)
    mode, kind, _ = entry.split(b"\t", 1)[0].split()
    if kind != b"blob" or mode not in {b"100644", b"100755"}:
        raise ValueError(f"Deposit archive input must be a regular file: {path}")
    return subprocess.check_output(["git", "cat-file", "blob", f"{ARCHIVE_REF}:{name}"], cwd=root)


def stage(destination, manuscript_root):
    from analyses.amines.records import catalog

    if destination.exists() and any(destination.iterdir()):
        raise ValueError(f"Deposit destination is not empty: {destination}")
    commit = clean_revision(ROOT)
    manuscript_commit = manuscript_revision(manuscript_root)
    failures = scan(ROOT) + scan(manuscript_root, allowed_line=published_reference_line)
    if failures:
        raise SystemExit("\n".join(failures))
    tracked = subprocess.check_output(["git", "ls-files", "-z"], cwd=ROOT, text=True).split("\0")
    manuscript_paths = subprocess.check_output(
        ["git", "ls-files", "-z"], cwd=manuscript_root, text=True,
    ).split("\0")
    if NUMBER_SOURCES.as_posix() not in manuscript_paths:
        raise ValueError(f"Commit the generated {NUMBER_SOURCES} in the Publications checkout before staging.")
    selected = {Path("LICENSE"), Path("pyproject.toml"), Path("uv.lock"), LATEX / NUMBER_SOURCES}
    retained = catalog()
    number_sources = json.loads((manuscript_root / NUMBER_SOURCES).read_text())
    selected.update(Path(path) for path, row in retained.items()
                    if row["disposition"] not in {"comparison-only", "orphan", "notebook-input"})
    selected.update(Path(path) for path, row in number_sources.items() if row["read"])
    # The locked dev group references the local eNRTL package.
    packaging = {"mea_enrtl/pyproject.toml", "mea_enrtl/README.md"}
    for name in filter(None, tracked):
        path = Path(name)
        if (name in packaging
                or name.startswith(("src/MEA/", "scripts/deposit_examples/", "mea_enrtl/src/"))
                or name.startswith("analyses/amines/") and path.suffix in {".py", ".qmd"}
                or path == Path("analyses/amines/number-collisions.json")
                or path == Path("analyses/amines/sources.json")):
            selected.add(path)
    for name in filter(None, manuscript_paths):
        path = Path(name)
        if len(path.parts) == 1 or path.parts[0] in {"sections", "tables", "styles", "figures", "submission"}:
            if (path.suffix in {".tex", ".bib", ".cls", ".bst", ".sty"}
                    or path.name == ".latexmkrc" or path.is_relative_to("figures")
                    or path.name.startswith("graphical_abstract.")):
                selected.add(LATEX / path)
    wheels = engine_wheels(manuscript_root)
    selected.update(wheels)
    for path in sorted(selected):
        manuscript_path = path.relative_to(LATEX) if path.is_relative_to(LATEX) else None
        source = manuscript_root / manuscript_path if manuscript_path is not None else ROOT / path
        if path.is_absolute() or ".." in path.parts or path_is_blocked(path.as_posix()) or source.is_symlink():
            raise ValueError("Deposit input violates the source path rules")
        if source.is_file():
            value = source.read_bytes()
        elif manuscript_path is None:
            value = archive_bytes(ROOT, path)
        else:
            raise FileNotFoundError(path)
        if expected_input := wheels.get(path) or retained.get(path.as_posix(), {}).get("sha256"):
            if sha256(value).hexdigest() != expected_input:
                raise ValueError(f"Changed deposit input: {path}")
        if manuscript_path == Path("references.bib"):
            value = b"".join(line for line in value.splitlines(keepends=True)
                             if not published_reference_line(b"references.bib", line.rstrip(b"\r\n")))
        output = destination / path
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_bytes(value)
    (destination / "provenance").mkdir(exist_ok=True)
    write_json(destination / "provenance/source.json", dict(
        commit=commit, manuscript_commit=manuscript_commit,
        submission_metadata_sha256=sha256((manuscript_root / SUBMISSION).read_bytes()).hexdigest(),
        files=len(selected), wheel_sha256={path.as_posix(): digest for path, digest in wheels.items()},
    ))
    shutil.copyfile(ROOT / "scripts/deposit_examples/README.md", destination / "README.md")
    print(f"Staged {len(selected)} inputs at {destination}")


def rebuild(destination, manuscript_root):
    provenance = json.loads((destination / "provenance/source.json").read_text())
    if manuscript_revision(manuscript_root) != provenance.get("manuscript_commit"):
        raise ValueError("Check out the staged Publications revision before rebuilding the deposit.")
    latex = destination / LATEX
    env = {**os.environ, "TEXINPUTS": "./styles//:"}
    env.pop("VIRTUAL_ENV", None)
    with TemporaryDirectory() as directory:
        displays = subprocess.run(
            ["uv", "run", "--locked", "python", "-m", "analyses.amines.displays",
             "--check", "--latex-root", str(latex)],
            cwd=destination, env={**env, "UV_PROJECT_ENVIRONMENT": directory}, text=True, stdout=subprocess.PIPE,
        )
    print(displays.stdout, end="", flush=True)
    displays.check_returncode()
    for name in ("supplement", "main", "supplement", "main"):
        subprocess.run(["latexmk", "-g", "-pdf", "-interaction=nonstopmode", "-halt-on-error",
                        "-outdir=builds", f"{name}.tex"], cwd=latex, env=env, check=True)
    checks = {}
    for name in ("main", "supplement"):
        path = latex / "builds" / f"{name}.pdf"
        reference = manuscript_root / "builds" / path.name
        actual = pdf_text(path)
        (destination / "provenance" / f"{name}.txt").write_bytes(actual)
        checks[name] = {
            "pdf_sha256": sha256(path.read_bytes()).hexdigest(),
            "reference_pdf_sha256": sha256(reference.read_bytes()).hexdigest(),
            "layout_text_matches": actual == pdf_text(reference),
            "pages": actual.count(b"\f"),
            "undefined_references_or_citations": bool(re.search(
                r"Warning:.*undefined", path.with_suffix(".log").read_text(errors="replace"),
            )),
        }
    write_json(destination / "provenance" / "rebuild-check.json", {**checks, "displays": displays.stdout.strip()})
    if not all(row["layout_text_matches"] and not row["undefined_references_or_citations"]
               for row in checks.values()):
        raise ValueError("Rebuilt PDF text differs or cross-references remain undefined")
    for name in checks:
        subprocess.run(["latexmk", "-c", "-outdir=builds", f"{name}.tex"],
                       cwd=latex, env=env, check=True)


def pdf_text(path):
    return subprocess.check_output(["pdftotext", "-layout", str(path), "-"])


def seal(destination):
    paths = sorted(path for path in destination.rglob("*") if path.is_file()
                   and not any((part.startswith(".") and part != ".latexmkrc") or part == "__pycache__"
                               or part.endswith(".egg-info")
                               for part in path.relative_to(destination).parts)
                   and path.name != "SHA256SUMS")
    (destination / "SHA256SUMS").write_text("".join(
        f"{sha256(path.read_bytes()).hexdigest()}  {path.relative_to(destination).as_posix()}\n" for path in paths))
    print(f"Recorded {len(paths)} checksums")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("stage", "rebuild", "seal"))
    parser.add_argument("destination", type=Path)
    parser.add_argument("--manuscript-root", type=Path, default=DEFAULT_MANUSCRIPT,
                        help="Publications manuscript checkout (default: sibling Publications/papers/amine-thermodynamics)")
    args = parser.parse_args()
    destination = args.destination.resolve()
    try:
        if args.operation == "seal":
            seal(destination)
        else:
            {"stage": stage, "rebuild": rebuild}[args.operation](destination, args.manuscript_root.resolve())
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
