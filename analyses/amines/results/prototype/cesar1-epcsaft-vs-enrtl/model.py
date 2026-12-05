"""CESAR1 declaration from Paper 1 AMP and fixed-shared A12 PZ."""

import copy
import gzip
import json
import math
import sys
import tempfile
from functools import lru_cache
from pathlib import Path
from zipfile import ZipFile
from importlib import import_module

import epcsaft
from epcsaft import equilibrium as eq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
sys.path.insert(0, str(ROOT))
sle = import_module("analyses.amines.results.prototype.pz-fosbol-sle.run")

AMP, PZ, W, CO2 = sle.AMP, sle.PZ, sle.WATER, sle.CO2
NN = (AMP, PZ)
ION = ("protonated-aminomethylpropanol", "piperazine-carbamate")


def amp_temperature_status(T):
    """Temperature applicability of the inherited AMP parameters on the bubble grid."""
    if not 293.15 <= T <= 393.15:
        return "outside AMP candidate range"
    if not 313.15 <= T <= 353.15:
        return "outside AMP working range, within candidate range"
    return "within AMP working range"


@lru_cache
def base():
    sle.verify()
    with tempfile.TemporaryDirectory() as tmp:
        archive = sle.stage0.HERE / "a12_inputs.zip"
        sle.checked(
            archive, "7285551c2f859ecb0e468e3404c328b668ce1d30f8789a9a3bd02483b04ccb39"
        )
        with ZipFile(archive) as z:
            z.extractall(tmp)
        _, _, p = sle.stage0.endpoint(Path(tmp))
        p = sle.stage0.fixed_shared_point(p)

    def endpoint(a):
        return json.loads(
            gzip.decompress(
                (
                    ROOT / f"analyses/amines/results/move/{a}/reported/fit/A.json.gz"
                ).read_bytes()
            )
        )["endpoint"]

    sle.checked(
        ROOT / "analyses/amines/results/move/amp/reported/fit/A.json.gz",
        "3cdbac1d2d36bee0651e564788b162cd1d35be38c9f575cf4a4166d7404e7ad6",
    )
    sle.blending.AMINE_IDS["pz"] = PZ
    b = sle.blending.assemble_blend(
        {
            "amp": {"point": endpoint("amp")},
            "mea": {"point": endpoint("mea")},
            "pz": {"point": p},
        },
        "amp",
        "pz",
    )
    ratios = b["neutral_ref"]["solute_molality_ratios"]
    charges = {
        c["component_id"]: c["fixed"]["charge_number"]["value"]["magnitude"]
        for c in b["mapping"]["components"]
    }
    cats = [c for c in ratios if charges[c] > 0 and c != "hydronium-cation"]
    balance = -sum(charges[c] * r for c, r in ratios.items() if c not in cats)
    for c in cats:
        ratios[c] = balance / sum(charges[k] for k in cats)
    assert abs(sum(charges[k] * r for k, r in ratios.items())) < 1e-12
    return b


class Model:
    def __init__(self, k=0.0, ion=0.0):
        self.b = b = dict(base())
        m = copy.deepcopy(b["mapping"])
        for pair, val in [(NN, k), (ION, ion)]:
            (p,) = [
                p
                for p in m["pairs"]
                if {p["component_id_a"], p["component_id_b"]} == set(pair)
            ]
            (n,) = [n for n in p["coefficients"] if n["family"] == "k_ij"]
            assert n["value"]["magnitude"] == 0
            n["value"]["magnitude"] = float(val)
        b["params"] = epcsaft.Parameters.from_mapping(m)
        b["model"] = epcsaft.Mixture(b["params"])
        self.stock = {W: 1000 / 18.01528, AMP: 5.0, PZ: 2.5}
        self.ids = list(b["params"].component_ids)
        ref = eq.NeutralReference(**b["neutral_ref"])
        rx = sle.blending.make_blend_bubble(
            b, 313.0, {W: 55, AMP: 5, PZ: 2.5, CO2: 1}
        ).reactions
        self.liquid = sle.Liquid(b["model"], self.ids, b["masses"], ref, rx)
        self.liquid.laws = json.loads((sle.HERE / "summary.json").read_text())[
            "law_abc"
        ]

    def bubble(self, T, alpha, xamp=None, xpz=None):
        # This reaction-solver interval permits extrapolation of the inherited AMP parameters.
        if not 293.15 <= T <= 403.15:
            raise ValueError(
                f"{T} K outside declared reaction interval [293.15,403.15] K"
            )
        feed = dict(self.stock)
        if alpha:
            feed[CO2] = alpha * (feed[AMP] + feed[PZ])
        if xamp is not None:
            feed = {W: 1 - xamp - xpz, AMP: xamp, PZ: xpz}
        prob = sle.blending.make_blend_bubble(
            self.b, T, feed, 1e4 * math.exp(0.036 * (T - 313))
        )
        if not alpha:
            active = {
                W,
                AMP,
                PZ,
                "hydronium-cation",
                "hydroxide-anion",
                "piperazinium",
                "piperazinediium",
                "protonated-aminomethylpropanol",
            }
            phases = prob.phases
            phases[0].support = [i for i in self.ids if i in active]
            phases[1].support = [W, AMP, PZ]
            prob.phases = phases
            prob.reactions = [
                r for r in prob.reactions if set(r.stoichiometry) <= active
            ]
        res = sle.blending.solve_with_fallback(self.b["model"], prob)
        if not res.requested_tolerance_met:
            raise ValueError(f"{res.message}; residuals={res.residuals}")
        y = res.phase_mole_fractions(1)
        return (
            dict(
                P_kPa=res.pressure / 1000,
                pCO2_kPa=res.pressure * y[self.ids.index(CO2)] / 1000,
                y_AMP=y[self.ids.index(AMP)],
                y_PZ=y[self.ids.index(PZ)],
            ),
            prob,
            res,
        )


if __name__ == "__main__":
    print(base()["params"].component_ids)
    m = Model()
    print(m.bubble(313.0, 0.3)[0], m.bubble(333.0, 0, 0.02, 0.03)[0])
