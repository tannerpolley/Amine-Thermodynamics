"""Record and verify the tracked display inputs consumed by Publications."""

import json
import re
import subprocess
from datetime import UTC, datetime, timedelta
from hashlib import sha256
from pathlib import Path

MANIFEST = Path("displays/export/manifest.json")
REPO = "Amine-Thermodynamics"
F4 = "analyses/mea_parameter_bundle/results/salt-anchored-435/MEA/evidence/F4"
MEA = "data/reference/MEA"
ARTIFACT_PATHS = {
    **{
        f"move_{amine}_summary": f"analyses/amines/results/move/{amine}/reported/properties/summary.json.gz"
        for amine in ("mea", "dea", "mdea", "amp")
    },
    "f4_canonical_pressure": f"{F4}/canonical-pressure.csv",
    "f4_fitted_rows": f"{F4}/fitted-rows.csv",
    "f4_species_figure_data": f"{F4}/species-figure-data.csv",
    "mea_speciation_target_membership": f"{MEA}/manifests/speciation_target_membership.csv",
    "mea_canonical_vle_observations": f"{MEA}/observations/vapor_liquid_equilibrium/Canonical_VLE_Observations.csv",
}


def git(root: Path, *args: str) -> bytes:
    result = subprocess.run(["git", *args], cwd=root, capture_output=True)
    if result.returncode:
        raise ValueError(result.stderr.decode(errors="replace").strip() or "Git ancestry check failed")
    return result.stdout


def tracked_artifact_digest(root: Path, commit: str, path: str) -> str:
    return sha256(git(root, "cat-file", "blob", f"{commit}:{path}")).hexdigest()


def artifact_digest(root: Path, head: str, path: str) -> str:
    digest = tracked_artifact_digest(root, head, path)
    if sha256((root / path).read_bytes()).hexdigest() != digest:
        raise ValueError(f"working tree SHA-256 mismatch: {path}")
    return digest


def export_manifest(root: Path) -> int:
    head = git(root, "rev-parse", "HEAD").decode().strip()
    manifest = {
        "schema_version": 1,
        "repo": REPO,
        "commit": head,
        "generated_at": datetime.now(UTC).isoformat(timespec="seconds").replace("+00:00", "Z"),
        "artifacts": {
            name: {"path": path, "sha256": artifact_digest(root, head, path)}
            for name, path in ARTIFACT_PATHS.items()
        },
    }
    destination = root / MANIFEST
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return len(manifest["artifacts"])


def check_manifest(root: Path) -> int:
    manifest = json.loads((root / MANIFEST).read_text(encoding="utf-8"))
    fields = {"schema_version", "repo", "commit", "generated_at", "artifacts"}
    if not isinstance(manifest, dict) or manifest.keys() != fields:
        raise ValueError("expected the five schema v1 fields")
    if type(manifest["schema_version"]) is not int or manifest["schema_version"] != 1:
        raise ValueError("expected schema_version 1")
    if manifest["repo"] != REPO:
        raise ValueError(f"repo must be {REPO}")
    head = git(root, "rev-parse", "HEAD").decode().strip()
    commit = manifest["commit"]
    if (not isinstance(commit, str) or not re.fullmatch(r"[0-9a-f]{40}", commit)
            or git(root, "cat-file", "-t", commit) != b"commit\n"):
        raise ValueError("commit must be a full lowercase Git commit SHA")
    try:
        git(root, "merge-base", "--is-ancestor", commit, head)
    except ValueError as error:
        raise ValueError("generating commit must be an ancestor of or equal to HEAD") from error

    timestamp = manifest["generated_at"]
    try:
        utc = (isinstance(timestamp, str) and "T" in timestamp
               and datetime.fromisoformat(timestamp).utcoffset() == timedelta(0))
    except ValueError:
        utc = False
    if not utc:
        raise ValueError("generated_at must be an ISO 8601 UTC timestamp")

    artifacts = manifest["artifacts"]
    if not isinstance(artifacts, dict) or artifacts.keys() != ARTIFACT_PATHS.keys():
        raise ValueError("artifacts must list the contracted logical names")
    for name, path in ARTIFACT_PATHS.items():
        artifact = artifacts[name]
        if not isinstance(artifact, dict) or artifact.keys() != {"path", "sha256"} or artifact["path"] != path:
            raise ValueError(f"artifact {name!r} must specify path {path} and sha256")
        digest = artifact["sha256"]
        if not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest):
            raise ValueError(f"artifact {name!r} requires a lowercase SHA-256")
        if artifact_digest(root, head, path) != digest:
            raise ValueError(f"artifact {name!r} SHA-256 mismatch: {path}")
        if commit != head and tracked_artifact_digest(root, commit, path) != digest:
            raise ValueError(f"artifact {name!r} SHA-256 mismatch at generating commit {commit}: {path}")
    return len(artifacts)
