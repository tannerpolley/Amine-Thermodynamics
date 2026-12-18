"""Regression checks for the manuscript handoff and the retained-data renderer."""

import hashlib
import json
from hashlib import sha256

import numpy as np
from matplotlib.figure import Figure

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
    inputs = json.loads((flagship.ROOT / "analyses/authority.json").read_text())[
        "studies"
    ]["flagship-displays"]["current"]["inputs"]
    assert set(inputs.values()) == set(manifest["sources"])
    for name, digest in manifest["sources"].items():
        assert sha256((flagship.ROOT / name).read_bytes()).hexdigest() == digest


def test_regeneration_matches_reviewed_figures(tmp_path, monkeypatch):
    save = Figure.savefig

    def check_plot(fig, path, **kwargs):
        def series(ax):
            return [line for line in ax.lines if line.get_marker() != "None"]

        if path.name == EXPECTED[0]:
            labs = [line for ax in fig.axes[:3] for line in series(ax)]
            assert len({line.get_label() for line in labs}) == 9
            assert sum(len(line.get_xdata()) for line in labs) == 363
        elif path.name == EXPECTED[2]:
            hydrolysis = series(fig.axes[1])[1]
            assert min(hydrolysis.get_xdata()) == 0
            assert np.isclose(max(hydrolysis.get_xdata()), 0.5)
        elif path.name == EXPECTED[3]:
            sizes = [len(line.get_xdata()) for line in series(fig.axes[2])]
            assert sizes == [52, 60, 28, 16]
            assert sum(sizes) == 156
        elif path.name == EXPECTED[4]:
            assert [t.get_text() for t in fig.axes[0].texts] == [
                "0/2,484",
                "0/1,170",
                "0/582",
                "0/630",
                "561/1,170",
                "106/630",
                "46/630",
            ]
            assert round(series(fig.axes[3])[3].get_ydata()[0], 2) == 10.46
        elif path.name == EXPECTED[5]:
            for ax, sizes in zip(
                fig.axes[3:], [[52], [58], [159], [28, 14]], strict=True
            ):
                assert [len(line.get_xdata()) for line in series(ax)] == sizes
                assert ax.get_xlim() == ax.get_ylim()
                np.testing.assert_array_equal(ax.get_xticks(), ax.get_yticks())
        elif path.name == EXPECTED[6]:
            assert "Prior PZ C4-heat" in [t.get_text() for t in fig.legends[0].texts]
            packet = flagship.paper.read_json(
                flagship.paper.INPUT_PATHS["cesar1_packet"]
            )
            prior = packet["comparisons"]["A12"]["C4-heat"]["properties"]
            cohorts = [
                "unloaded_P",
                "Hartono_CO2",
                "Hartono_CESAR_heat",
                "Hartono_CESAR_P",
                "Morlando_P_supported",
                "Morlando_heat",
                "Bruder_CO2",
                "Tong_P",
                "Li_CO2_supported",
            ]
            diamonds = [
                line for line in series(fig.axes[0]) if line.get_marker() == "D"
            ]
            np.testing.assert_array_equal(
                [line.get_xdata()[0] for line in diamonds],
                [prior[key]["AARD_percent"] for key in cohorts],
            )
        return save(fig, path, **kwargs)

    monkeypatch.setattr(Figure, "savefig", check_plot)
    regenerated = flagship.generate(tmp_path)
    committed = json.loads((flagship.OUT / "manifest.json").read_text())
    assert regenerated["sources"] == committed["sources"]
    assert set(regenerated["figures"]) == set(committed["figures"])
    for name, digest in committed["figures"].items():
        pdf = flagship.OUT / "figures" / name
        assert hashlib.sha256(pdf.read_bytes()).hexdigest() == digest
        assert b"/Subtype /Image" not in (tmp_path / "figures" / name).read_bytes()
    assert regenerated["figures"] == flagship.generate(tmp_path / "repeat")["figures"]
