import json
import shutil
import subprocess
import sys
from hashlib import sha256
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
STUDY = "analyses/study"
RESULT = f"{STUDY}/results/summary.csv"
INPUT = f"{STUDY}/feed.csv"
LEGACY = f"{STUDY}/results/legacy"


def git(repo, *args):
    return subprocess.run(["git", *args], cwd=repo, check=True, capture_output=True, text=True).stdout.strip()


def write(repo, path, content):
    target = repo / path
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(content, encoding="utf-8")


def cli(repo, script, *args):
    return subprocess.run([sys.executable, str(script), *args], cwd=repo, capture_output=True, text=True)


def authority(repo, *args):
    return cli(repo, SCRIPTS / "check_analysis_authority.py", *args)


def project(repo, *args):
    return cli(repo, repo / "scripts/validate_project.py", *args)


def expect(result, code, *messages):
    output = result.stdout + result.stderr
    assert result.returncode == code, output
    for message in messages:
        assert message in output, output


@pytest.fixture
def repo(tmp_path, monkeypatch):
    monkeypatch.delenv("PROJECT_DIFF_BASE", raising=False)
    git(tmp_path, "init", "-b", "main")
    git(tmp_path, "config", "user.name", "Authority Test")
    git(tmp_path, "config", "user.email", "authority-test@example.com")
    git(tmp_path, "config", "core.hooksPath", str(tmp_path / ".git/hooks"))
    scripts = tmp_path / "scripts"
    scripts.mkdir()
    for script in ("validate_project.py", "check_analysis_authority.py", "project_paths.py"):
        shutil.copyfile(SCRIPTS / script, scripts / script)
    shutil.copyfile(ROOT / ".gitignore", tmp_path / ".gitignore")
    git(tmp_path, "add", ".")
    git(tmp_path, "commit", "-m", "Project validation scripts")
    return tmp_path


@pytest.fixture
def enrolled(repo):
    write(repo, RESULT, "pressure_kpa\n100\n")
    write(repo, INPUT, "temperature_k\n313\n")
    write(repo, f"{LEGACY}/old.py", "pass\n")
    current = {
        "intended_use": "fixture",
        "review": "fixture review",
        "artifacts": {"summary": RESULT},
        "inputs": {"feed": INPUT},
        "fingerprint": "pending",
    }
    inventory = {
        "schema": 1,
        "studies": {
            "study": {
                "root": STUDY,
                "current": current,
                "supporting": {"feed": {"path": INPUT, "reader": "Fixture reader"}},
            },
        },
        "legacy_output_roots": [LEGACY],
    }
    inventory_path = "analyses/authority.json"
    write(repo, inventory_path, json.dumps(inventory))
    git(repo, "add", "analyses")
    fingerprint = authority(repo, "fingerprint", "--study", "study", "--staged")
    expect(fingerprint, 0)
    current["fingerprint"] = fingerprint.stdout.strip()
    write(repo, inventory_path, json.dumps(inventory))
    git(repo, "add", inventory_path)
    git(repo, "commit", "-m", "Enroll fixture study with frozen legacy code")
    return repo


def test_enrolled_repository_accepts_frozen_legacy_code(enrolled):
    expect(authority(enrolled, "validate", "--base-ref", "main"), 0, "0 error(s); enrolled; tracked tree")
    expect(authority(enrolled, "validate", "--staged"), 0, "0 error(s); enrolled; staged tree")


def test_legacy_root_rejects_new_undeclared_output(enrolled, monkeypatch):
    git(enrolled, "switch", "-c", "study-change")
    path = f"{LEGACY}/new.csv"
    write(enrolled, path, "pressure_kpa\n101\n")
    second_path = f"{LEGACY}/other.csv"
    write(enrolled, second_path, "pressure_kpa\n102\n")
    git(enrolled, "add", path, second_path)
    error = "new file under a legacy output root has no entry"
    expect(authority(enrolled, "validate", "--staged"), 1, error, path, second_path)
    expect(project(enrolled, "quick", "--staged"), 1, error, path, second_path)

    git(enrolled, "commit", "-m", "Add undeclared legacy output")
    expect(authority(enrolled, "validate", "--base-ref", "main"), 1, error, path, second_path)
    expect(project(enrolled, "structure", "--base-ref", "main"), 1, error, path, second_path)
    expect(project(enrolled, "structure"), 1, error, path, second_path)

    monkeypatch.setenv("PROJECT_DIFF_BASE", "missing-commit")
    expect(project(enrolled, "structure"), 1, error, path, second_path)

    base = git(enrolled, "rev-parse", "main")
    git(enrolled, "branch", "-f", "main", "HEAD")
    monkeypatch.setenv("PROJECT_DIFF_BASE", base)
    expect(project(enrolled, "structure"), 1, error, path, second_path)


def test_project_reports_invalid_explicit_base(repo):
    expect(project(repo, "structure", "--base-ref", "missing-commit"), 2, "--base-ref is not a commit")


def test_project_requires_authority_in_the_staged_tree(enrolled):
    inventory = "analyses/authority.json"
    git(enrolled, "rm", "--cached", inventory)
    assert (enrolled / inventory).is_file()
    expect(project(enrolled, "structure", "--staged"), 1, inventory, "repository must be enrolled")


@pytest.mark.parametrize("path", [
    ".pse-runs/test/result.csv",
    ".snakemake/log/output.log",
    "analyses/study/.snakemake/log/output.log",
    "analyses/_site/page.html",
])
def test_force_added_scratch_is_rejected_even_without_enrollment(repo, path):
    write(repo, path, "generated\n")
    git(repo, "check-ignore", path)
    git(repo, "add", "-f", path)
    error = "scratch or generated output must not be tracked"
    expect(authority(repo, "validate", "--staged"), 1, path, error)
    git(repo, "commit", "-m", "Force-add ignored scratch")
    expect(authority(repo, "validate", "--base-ref", "HEAD^"), 1, path, error)


def test_code_under_results_is_rejected_outside_legacy_root(enrolled):
    path = f"{STUDY}/results/run.py"
    write(enrolled, path, "pass\n")
    git(enrolled, "add", path)
    expect(authority(enrolled, "validate", "--staged"), 1, path, "code does not belong under results/ or figures/")


@pytest.mark.parametrize(("tier", "key", "path"), [
    ("current", "summary", RESULT),
    ("supporting", "feed", INPUT),
])
def test_resolve_checks_review_and_working_tree_for_current_members(enrolled, tier, key, path):
    args = ("resolve", "--study", "study", "--tier", tier, "--key", key, "--json")
    clean = authority(enrolled, *args)
    expect(clean, 0)
    record = json.loads(clean.stdout)
    assert (record["path"], record["tier"]) == (path, tier)
    if tier == "supporting":
        assert record["reader"] == "Fixture reader"
    else:
        assert record["review"] == "fixture review"

    write(enrolled, path, "changed\n")
    expect(authority(enrolled, *args), 1, "working-tree bytes differ from committed blob")
    git(enrolled, "add", path)
    git(enrolled, "commit", "-m", "Change a reviewed member")
    expect(authority(enrolled, *args), 1, "current fingerprint is stale")


def test_project_cli_enforces_all_changed_file_size_caps(enrolled):
    files = {
        "large.json": '"' + "x" * 102399 + '"',
        "overlong.json": "[\n" + "\n" * 2999 + "]",
        "large.csv": "x" * 1048577,
        "large.bin": "\0" * 5242881,
    }
    for path, content in files.items():
        write(enrolled, path, content)
    git(enrolled, "add", *files)
    messages = (
        "Oversized changed files:",
        "large.json: 102401 bytes > 102400",
        "overlong.json: 3001 lines > 3000",
        "large.csv: 1048577 bytes > 1048576",
        "large.bin: 5242881 bytes > 5242880",
    )
    expect(project(enrolled, "structure"), 1, *messages)

    (enrolled / "large.json").unlink()
    for path in ("overlong.json", "large.csv", "large.bin"):
        write(enrolled, path, "{}\n")
    expect(project(enrolled, "structure", "--staged"), 1, *messages)


def test_display_reads_require_reviewed_bytes(enrolled, monkeypatch):
    from analyses.amines import displays
    from scripts.check_analysis_authority import AuthorityError

    monkeypatch.setattr(displays, "ROOT", enrolled)
    monkeypatch.setattr(displays, "record_paths", {})
    monkeypatch.setattr(displays, "stage_records", {})
    monkeypatch.setattr(displays, "sources", {})
    catalog = {RESULT: {"record": "fixture", "disposition": "current", "c_disposition": "retain-in-place"}}
    displays.register_records(catalog)
    assert displays.read(RESULT) == [{"pressure_kpa": "100"}]

    write(enrolled, RESULT, "pressure_kpa\n101\n")
    with pytest.raises(AuthorityError, match="working-tree bytes differ from committed blob"):
        displays.read(RESULT)

    git(enrolled, "add", RESULT)
    git(enrolled, "commit", "-m", "Change a reviewed display input")
    displays.register_records(catalog)
    with pytest.raises(AuthorityError, match="current fingerprint is stale"):
        displays.read(RESULT)


def test_display_reads_verify_declared_input_only_records(enrolled, monkeypatch):
    from analyses.amines import displays
    from scripts.check_analysis_authority import AuthorityError

    input_path = "data/reference/MDEA/kuranov_fixture.csv"
    write(enrolled, input_path, "source_row,p_pa\n1,100\n2,200\n")
    git(enrolled, "add", input_path)
    inventory = json.loads((enrolled / "analyses/authority.json").read_text())
    inventory["studies"]["study"]["current"]["inputs"]["kuranov_only"] = input_path
    write(enrolled, "analyses/authority.json", json.dumps(inventory, indent=2) + "\n")
    git(enrolled, "add", "analyses/authority.json")
    fingerprint = authority(enrolled, "fingerprint", "--study", "study", "--staged")
    expect(fingerprint, 0)
    inventory["studies"]["study"]["current"]["fingerprint"] = fingerprint.stdout.strip()
    write(enrolled, "analyses/authority.json", json.dumps(inventory, indent=2) + "\n")
    git(enrolled, "add", "analyses/authority.json")
    git(enrolled, "commit", "-m", "Add input-only display record")

    monkeypatch.setattr(displays, "ROOT", enrolled)
    monkeypatch.setattr(displays, "record_paths", {})
    monkeypatch.setattr(displays, "stage_records", {})
    monkeypatch.setattr(displays, "sources", {})
    catalog = {input_path: {"record": "fixture", "disposition": "current", "c_disposition": "retain-in-place"}}
    displays.register_records(catalog)
    assert len(displays.read(input_path)) == 2

    write(enrolled, input_path, "source_row,p_pa\n1,100\n")
    with pytest.raises(AuthorityError, match="working-tree bytes differ from committed blob"):
        displays.read(input_path)

    git(enrolled, "add", input_path)
    git(enrolled, "commit", "-m", "Mutate input-only display record without re-review")
    displays.register_records(catalog)
    with pytest.raises(AuthorityError, match="current fingerprint is stale"):
        displays.read(input_path)


def test_deposit_recovers_only_regular_archive_inputs(repo):
    from scripts.stage_manuscript_deposit import archive_bytes

    path = Path("analyses/mea_parameter_bundle/results/retired.json")
    payload = b'{"retained": true}\r\n'
    (repo / path).parent.mkdir(parents=True)
    (repo / path).write_bytes(payload)
    symlink = path.with_name("symlink.json")
    (repo / symlink).symlink_to(path.name)
    git(repo, "add", str(path), str(symlink))
    git(repo, "commit", "-m", "Retain fixture bundle")
    git(repo, "tag", "archive/mea_parameter_bundle/pre-480-retirement")
    git(repo, "rm", str(path), str(symlink))
    git(repo, "commit", "-m", "Retire fixture bundle")

    assert sha256(archive_bytes(repo, path)).digest() == sha256(payload).digest()
    with pytest.raises(FileNotFoundError, match="missing.json"):
        archive_bytes(repo, path.with_name("missing.json"))
    with pytest.raises(ValueError, match="regular file"):
        archive_bytes(repo, symlink)
