"""Independent VLE campaigns on distinct analytical loading bases."""

import re
import json
import sys
from fit_blend import read
from curate import source, write
from model import Model, HERE, AMP, PZ, W
from evaluate import save


def extract():
    rows = []
    s, meta = source("P75577LC", "C4BQMZ5S")
    mark = s.index("Table A1\nExperimental equilibrium")
    for line in s[mark:].split("\f")[0].splitlines():
        if not re.fullmatch("[ 0-9.]+", line):
            continue
        for tc, lo, hi in zip(
            (40, 60, 80, 100, 120), (0, 34, 70, 106, 130), (34, 70, 106, 130, None)
        ):
            v = line[lo:hi].split()
            if v:
                rows.append(
                    dict(
                        table="A1",
                        page=1 + s[:mark].count("\f"),
                        T_C=tc,
                        alpha=v[0],
                        pCO2_kPa=v[1],
                        **meta,
                    )
                )
    assert len(rows) == 49
    write("bruder2011.csv", rows)
    s, meta = source("JG3DXGWQ", "P56Q27WW")
    rows = []
    for tab, cols, n in [(1, [0, 39, 81, 105], 3), (5, [0, 39, 75, 110], 4)]:
        mark = s.index(
            f"Table {tab}. " + ("High" if tab == 1 else "Low") + " temperature"
        )
        for line in s[mark:].split("\f")[0].splitlines():
            if not re.fullmatch("[ 0-9.]+", line):
                continue
            for j, (lo, hi) in enumerate(zip(cols, cols[1:] + [None])):
                v = line[lo:hi].split()
                if not v:
                    continue
                assert len(v) == n, (j, v)
                ma, mp = (2.3, 5.0) if j < 2 else (4.0, 2.0)
                t, a, p = v[:3]
                rows.append(
                    dict(
                        table=tab + j // 2,
                        page=1 + s[:mark].count("\f"),
                        T_C=t,
                        alpha_alkalinity=a,
                        alpha=float(a) * (ma + 2 * mp) / (ma + mp),
                        m_AMP=ma,
                        m_PZ=mp,
                        pCO2_kPa=p,
                        **meta,
                    )
                )
    write("li2013.csv", rows)


def predict(arm):
    fits = json.loads((HERE / "fits.json").read_text())
    m = Model(*{"C0": [], "C1": fits["C1"]["x"], "C2": fits["C2a"]["x"]}[arm])
    for name in ("bruder2011", "li2013"):
        rows = read(name + ".csv")
        for r in rows:
            m.stock = {
                W: 1000 / 18.01528,
                AMP: float(r.get("m_AMP", 5)),
                PZ: float(r.get("m_PZ", 2.5)),
            }
            try:
                r.update(
                    predicted=m.bubble(float(r["T_C"]) + 273.15, float(r["alpha"]))[0][
                        "pCO2_kPa"
                    ],
                    status="solved",
                )
            except ValueError as e:
                r.update(status=str(e))
        save(f"{arm}_{name}.csv", rows)


if __name__ == "__main__":
    if sys.argv[1] == "extract":
        extract()
    else:
        predict(sys.argv[1])
