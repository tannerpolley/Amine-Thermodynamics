"""Evaluate the selected endpoints with the retained campaign and process methods."""

import json
import math
import sys
from importlib import import_module
from unittest.mock import patch
from joint import OUT, study
import onsets
import predict

study.OUT = predict.OUT = onsets.OUT = OUT


def endpoint(arm):
    starts = [json.loads((OUT / f"{arm}_start{i}.json").read_text()) for i in range(2)]
    chosen = min(starts, key=lambda r: r["cost"])
    study.dump(f"{arm}.json", chosen)
    return chosen


def extended(arm, params):
    hot = import_module(
        "analyses.amines.results.prototype.epcsaft-high-t-caloric-reaction-unlock.study"
    )
    with patch.dict(sys.modules, study=hot):
        comparison = import_module(
            "analyses.amines.results.prototype.epcsaft-high-t-caloric-reaction-unlock.score"
        )
    model = hot.cesar_model(hot.SUITE["load_models"]())
    m = study.mixture(params)
    model.update(params=m.b["params"], model=m.b["model"])
    if arm in ("C4-heat", "C5-dicarb"):
        duty(hot, model, arm)
    rows = []
    for r in hot.read_csv(study.SRC / "morlando2025_vle_heat.csv"):
        t, a = float(r["T_K"]), float(r["alpha"])
        if t <= 403.15:
            continue
        assert t <= 423.15
        feed, n = hot.SUITE["feed_wt"](
            model, {hot.AMP: float(r["w_AMP"]), hot.PZ: float(r["w_PZ"])}
        )
        if a:
            val, _, _ = hot.SUITE["solve"](
                model,
                t,
                dict(feed, **{hot.CO2: a * n}),
                1e4 * math.exp(0.036 * (t - 313)),
            )
        else:
            val = comparison.unloaded(model, t, feed)
        rows.append(dict(r, **{k: v for k, v in val.items() if k not in r}))
    study.save(f"{arm}_morlando_extended.csv", rows)
    assert len(rows) == 44 and all(r["status"] == "available" for r in rows)


def duty(hot, model, arm):
    water = {
        float(r["T_K"]): {"total_latent_J_mol": float(r["total_latent_J_mol"])}
        for r in hot.read_csv(hot.HERE / "water_closure.csv")
    }
    results = hot.screen(model, {hot.AMP: 0.266, hot.PZ: 0.128}, arm, water)
    for name, rows in zip(
        ("duty", "duty_states", "duty_caloric"), results, strict=True
    ):
        study.save(f"{arm}_{name}.csv", rows)
    study.dump(f"{arm}_duty_tpd.json", hot.SUITE["TPD"])


if __name__ == "__main__":
    arm, group = sys.argv[1:]
    if group == "select":
        endpoint(arm)
    elif group == "prior-extended":
        params = {}
        if arm != "C0":
            r = json.loads(
                (OUT.parent / "cesar1-mdeapz-blend-refit" / f"{arm}.json").read_text()
            )
            params = dict(zip(r["keys"], r["x"]))
        extended(arm, params)
    elif group == "extended":
        r = json.loads((OUT / f"{arm}.json").read_text())
        extended(arm, dict(zip(r["keys"], r["x"])))
    elif group == "solids":
        predict.predict(arm, "solids")
        onsets.verify(arm)
    else:
        predict.predict(arm, group)
