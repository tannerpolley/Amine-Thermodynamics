"""Regression checks for the manuscript handoff and the retained-data renderer."""

import json
from hashlib import sha256

from analyses.paper2.displays import flagship

EXPECTED = """fig01-mea-pressure-residuals.pdf
fig02-mea-heat-and-salting-out.pdf
fig03-uq-profiles.pdf
fig04-dea-calorics-and-highT.pdf
fig05-phase-ablations-and-calorics.pdf
fig06-pz-vle-and-four-solids.pdf
fig07-cesar1-transfer-and-sle.pdf
fig08-mdeapz-transfer-and-sle.pdf
fig09-nonpz-blends-and-tpd-map.pdf
fig10-stripper-duties.pdf""".split()


def test_manuscript_contract():
    folder = flagship.OUT
    receipt = folder / "manifest.json"
    assert receipt.stat().st_size < 100_000
    manifest = json.loads(receipt.read_text())
    assert sorted(manifest["figures"]) == EXPECTED
    for filename, digest in manifest["figures"].items():
        raw = (folder / "figures" / filename).read_bytes()
        assert raw.startswith(b"%PDF-") and len(raw) < 5_000_000
        assert b"/Subtype /Image" not in raw
        assert sha256(raw).hexdigest() == digest
    for name, digest in manifest["sources"].items():
        assert sha256((flagship.ROOT / name).read_bytes()).hexdigest() == digest


def test_regeneration_matches_reviewed_figures(tmp_path):
    regenerated = flagship.generate(tmp_path)
    assert regenerated == json.loads((flagship.OUT / "manifest.json").read_text())
