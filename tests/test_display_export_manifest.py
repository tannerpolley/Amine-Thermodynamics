import json
import subprocess
import sys
from pathlib import Path

import pytest

from analyses.amines.export_manifest import MANIFEST, check_manifest, export_manifest

ROOT = Path(__file__).resolve().parents[1]


def test_tracked_export_manifest_passes_cli_without_publications(tmp_path):
    result = subprocess.run(
        [sys.executable, "-m", "analyses.amines.displays", "--check-manifest",
         "--latex-root", str(tmp_path / "missing")],
        cwd=ROOT, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr


@pytest.fixture
def export_repo(tmp_path):
    data = json.loads((ROOT / MANIFEST).read_text(encoding="utf-8"))
    for artifact in data["artifacts"].values():
        path = tmp_path / artifact["path"]
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes((ROOT / artifact["path"]).read_bytes())

    def git(*args):
        subprocess.run(["git", *args], cwd=tmp_path, check=True, capture_output=True)

    git("init")
    git("-c", "user.name=Export test", "-c", "user.email=export@example.invalid",
        "commit", "--allow-empty", "-m", "Before display inputs")
    git("add", ".")
    git("-c", "user.name=Export test", "-c", "user.email=export@example.invalid",
        "commit", "-m", "Retain display inputs")
    export_manifest(tmp_path)
    assert check_manifest(tmp_path) == 9
    return tmp_path


@pytest.mark.parametrize("tamper", ["bytes", "digest"])
def test_export_manifest_detects_tampering(export_repo, tamper):
    manifest = export_repo / MANIFEST
    data = json.loads(manifest.read_text(encoding="utf-8"))
    artifact = data["artifacts"]["move_mea_summary"]
    if tamper == "bytes":
        with (export_repo / artifact["path"]).open("ab") as stream:
            stream.write(b"!")
    else:
        artifact["sha256"] = "0" * 64
        manifest.write_text(json.dumps(data), encoding="utf-8")

    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        check_manifest(export_repo)


def test_check_manifest_cli_rejects_commit_before_artifacts(export_repo, monkeypatch, capsys):
    from analyses.amines import displays

    ancestor = subprocess.check_output(["git", "rev-parse", "HEAD^"], cwd=export_repo, text=True).strip()
    manifest = export_repo / MANIFEST
    data = json.loads(manifest.read_text(encoding="utf-8"))
    data["commit"] = ancestor
    manifest.write_text(json.dumps(data), encoding="utf-8")
    monkeypatch.setattr(displays, "ROOT", export_repo)
    monkeypatch.setattr(sys, "argv", ["displays", "--check-manifest"])

    with pytest.raises(SystemExit) as error:
        displays.main()

    assert error.value.code == 1
    stderr = capsys.readouterr().err
    assert str(MANIFEST) in stderr
    assert data["artifacts"]["move_mea_summary"]["path"] in stderr
