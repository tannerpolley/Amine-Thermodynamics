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


@pytest.mark.parametrize("tamper", ["bytes", "digest"])
def test_export_manifest_detects_tampering(tmp_path, tamper):
    data = json.loads((ROOT / MANIFEST).read_text(encoding="utf-8"))
    for artifact in data["artifacts"].values():
        path = tmp_path / artifact["path"]
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes((ROOT / artifact["path"]).read_bytes())

    def git(*args):
        subprocess.run(["git", *args], cwd=tmp_path, check=True, capture_output=True)

    git("init")
    git("add", ".")
    git("-c", "user.name=Export test", "-c", "user.email=export@example.invalid",
        "commit", "-m", "Retain display inputs")
    export_manifest(tmp_path)
    assert check_manifest(tmp_path) == 9

    manifest = tmp_path / MANIFEST
    data = json.loads(manifest.read_text(encoding="utf-8"))
    artifact = data["artifacts"]["move_mea_summary"]
    if tamper == "bytes":
        with (tmp_path / artifact["path"]).open("ab") as stream:
            stream.write(b"!")
    else:
        artifact["sha256"] = "0" * 64
        manifest.write_text(json.dumps(data), encoding="utf-8")

    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        check_manifest(tmp_path)
