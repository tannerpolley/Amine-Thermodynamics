"""Bind the approved PZ endpoint and replay the #465 calibration."""
# ruff: noqa: E402

import csv
import gzip
import json
from functools import cache, lru_cache
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from analyses.amines.wheel import ROOT, verify
from analyses.pz import pz

HERE = Path(__file__).resolve().parent
PRIOR = ROOT / "analyses/amines/results/prototype/cesar1-joint-heat-dicarbamate"
with patch.object(sys, "path", [str(PRIOR), *sys.path]):
    import joint
    from joint import fit, study
    from morlando import GROUPS as GROUPS

CESAR = study.model
PRIOR_MIXTURE = study.mixture
SLE = CESAR.sle
AMP, PZ, W, CO2 = CESAR.AMP, CESAR.PZ, CESAR.W, CESAR.CO2
ROUND4 = pz.RESULTS / "reported/extension-4/fit.json.gz"
ROUND4_HASH = "17efab1cab1e8e5c1fa9dbaa9f2665eb2a539af88c2595235413f135ea64dc7f"
AMP_HASH = "3cdbac1d2d36bee0651e564788b162cd1d35be38c9f575cf4a4166d7404e7ad6"
ARMS = ("C0", "C4-heat", "C5-dicarb")
STOCK = {AMP: 0.266, PZ: 0.128}
BLOCKS = ("Hartono_partial", "Hartono_unloaded", "Fosbol_T3", "Hartono_heat")


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write(name, rows):
    data = HERE / name
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with data.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def dump(name, value):
    pz.save(HERE / name, value)


def dump_tpd(arm, rows):
    """Retain a single ordered arm ledger, splitting only at the size limit."""

    def chunks(entries):
        data = gzip.compress(
            (
                json.dumps(entries, allow_nan=False, separators=(",", ":")) + "\n"
            ).encode(),
            mtime=0,
        )
        if len(data) > 4 * 1024**2:
            mid = len(entries) // 2
            assert mid, "single parent exceeds the retained ledger cap"
            yield from chunks(entries[:mid])
            yield from chunks(entries[mid:])
        else:
            yield data

    parts = list(chunks(rows))
    base = f"{arm}_tpd"
    paths = [
        HERE / (f"{base}-{i:02d}.json.gz" if len(parts) > 1 else f"{base}.json.gz")
        for i in range(1, len(parts) + 1)
    ]
    for stale in HERE.glob(f"{base}*.json.gz"):
        if stale not in paths:
            stale.unlink()
    for path, data in zip(paths, parts, strict=True):
        tmp = path.with_suffix(".tmp")
        tmp.write_bytes(data)
        tmp.replace(path)


@cache
def point():
    record = pz.load(pz.checked(ROUND4, ROUND4_HASH))
    assert record["wheel"] == verify() == pz.WHEEL
    return record["endpoint"]


def refit_solids():
    data = SLE.read_rows(
        SLE.HERE / "fosbol_2011_sle.csv",
        "fa77edaa897fa640ba6d069bf68c627278471485f930281812b4643ea520b41e",
    )
    endpoint = point()
    with pz.route_context() as route:
        liquid = SLE.from_spec(route.bind(endpoint), endpoint)
    fitted = SLE.fit_solids(liquid, data)
    fixed = pz.load(SLE.HERE / "summary.json")["law_abc"][SLE.ICE]
    np.testing.assert_allclose(liquid.laws[SLE.ICE], fixed, atol=1e-12, rtol=0)
    liquid.laws[SLE.ICE] = fixed
    write("fosbol_table1_fit.csv", [row for row in fitted if row["parameters"] == 2])
    dump("solid_laws.json", liquid.laws)
    SLE.Liquid.lnq.cache_clear()


@cache
def base():
    endpoint = point()
    donors = {"pz": {"point": endpoint}}
    for a in ("amp", "mea"):
        path = ROOT / f"analyses/amines/results/move/{a}/reported/fit/A.json.gz"
        if a == "amp":
            pz.checked(path, AMP_HASH)
        donors[a] = {"point": pz.load(path)["endpoint"]}
    with patch.dict(SLE.blending.AMINE_IDS, pz=PZ):
        blend = SLE.blending.assemble_blend(donors, "amp", "pz")
    ratios = blend["neutral_ref"]["solute_molality_ratios"]
    charge = {
        c["component_id"]: c["fixed"]["charge_number"]["value"]["magnitude"]
        for c in blend["mapping"]["components"]
    }
    cats = [c for c in ratios if charge[c] > 0 and c != "hydronium-cation"]
    anion_charge = sum(charge[c] * r for c, r in ratios.items() if c not in cats)
    for c in cats:
        ratios[c] = -anion_charge / sum(charge[k] for k in cats)
    assert abs(sum(charge[c] * r for c, r in ratios.items())) <= 1e-14
    return blend


@cache
def solid_laws():
    return pz.load(HERE / "solid_laws.json")


def mixture(changes):
    with patch.object(CESAR, "base", base):
        result = PRIOR_MIXTURE(changes)
    result.liquid.laws = solid_laws()
    return result


def residual(keys, x):
    with patch.object(study, "mixture", mixture), patch.object(fit, "mixture", mixture):
        return joint.residual(keys, x)


def start(arm, i):
    old = pz.load(study.OUT / "C4.json")
    keys, x = old["keys"], old["x"]
    if arm == "C5-dicarb":
        keys.append("A-PDC")
        x.append(0.0)
    if i:
        x = [
            v + (35 if k.endswith(":s") else 0.08 * (-1) ** j)
            for j, (k, v) in enumerate(zip(keys, x, strict=True))
        ]
    hi = [300.0 if k.endswith(":s") else 1.0 for k in keys]
    return arm, i, keys, x, [-v for v in hi], hi


def native_optimizer(keys):
    from scipy.optimize import least_squares
    from uncertainty import exact_jacobian

    @lru_cache(maxsize=1)
    def evaluate(x):
        return exact_jacobian(keys, x)

    def solve(_fun, initial, *, jac, **options):
        del jac
        return least_squares(
            lambda x: evaluate(tuple(x))[0],
            initial,
            jac=lambda x: evaluate(tuple(x))[1],
            **options,
        )

    return solve


def run_fit(arm, i):
    args = start(arm, i)
    exact = arm == "C5-dicarb"
    optimizer = native_optimizer(args[2]) if exact else fit.least_squares
    with (
        patch.object(fit, "residual", residual),
        patch.object(fit, "dump", dump),
        patch.object(fit, "least_squares", optimizer),
    ):
        r = fit.fit(args)
    if exact:
        r["optimizer_jacobian"] = "native exact"
        assert r["replay_max_abs"] < 1e-8, r["replay_max_abs"]
        dump(f"{arm}_start{i}.json", r)
    values = residual(r["keys"], r["x"])
    write(
        f"{arm}_start{i}_replay.csv",
        [
            dict(block=label, source_row=j + 1, weighted_residual=v)
            for label, block in zip(
                BLOCKS, np.split(values, [43, 79, 103]), strict=True
            )
            for j, v in enumerate(block)
        ],
    )


def coefficients(arm):
    if arm == "C0":
        return {}
    r = pz.load(HERE / f"{arm}.json")
    return dict(zip(r["keys"], r["x"], strict=True))


def select(arms=ARMS[1:]):
    for arm in arms:
        starts = [pz.load(HERE / f"{arm}_start{i}.json") for i in range(2)]
        i = min(range(2), key=lambda i: starts[i]["cost"])
        dump(f"{arm}.json", dict(starts[i], start_index=i))


if __name__ == "__main__":
    if sys.argv[1] == "solids":
        refit_solids()
    elif sys.argv[1] == "select":
        select()
    else:
        run_fit(sys.argv[1], int(sys.argv[2]))
