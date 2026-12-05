"""Hartono multiblend pressure and heat panels used for pooled eNRTL comparisons."""

import re
import json
import sys
from curate import source, write
from fit_blend import read
from model import HERE, Model, AMP, PZ, W
from evaluate import heat, save

STOCK = {9: (0.8, 6.1), 10: (2.3, 4.7), 11: (3.6, 3.6), 13: (6.7, 0.8)}


def extract():
    text, meta = source("JJXAM5ET", "MTJ4JDPP")
    rows = []
    for tab in (9, 10, 11, 13, 18):
        start = re.search(rf"^ *Table {tab}$", text, re.M).end()
        block = text[start:].split("\f")[0].split("Table " + str(tab + 1))[0]
        temps = [
            int(t)
            for t in re.findall(
                r"\b(\d{3})K\b",
                next(line for line in block.splitlines() if re.search(r"\b313K", line)),
            )
        ]
        for line in block.splitlines():
            v = line.split()
            # Table 13 omits one dash in the empty final panel on this printed line.
            if (
                tab == 13
                and v[:4] == ["36.8", "0.15", "0.77", "0.02"]
                and set(v[4:]) == {"-"}
            ):
                v = v[:4] + ["-"] * 12
            if len(v) != 4 * len(temps) or not re.fullmatch("[0-9.≥b -]+", " ".join(v)):
                continue
            for i, T in enumerate(temps):
                y, u, a, ua = v[4 * i : 4 * i + 4]
                if y == "-":
                    continue
                ma, mp = STOCK[11 if tab == 18 else tab]
                rows.append(
                    dict(
                        table=tab,
                        page=1 + text[:start].count("\f"),
                        m_AMP=ma,
                        m_PZ=mp,
                        T_K=T,
                        alpha=a,
                        property="heat" if tab == 18 else "P_kPa",
                        value=y,
                        u=u,
                        u_alpha=ua,
                        **meta,
                    )
                )
    write("hartono2021_other_blends.csv", rows)


def evaluate(arm):
    fits = json.loads((HERE / "fits.json").read_text())
    m = Model(*{"C0": [], "C1": fits["C1"]["x"], "C2": fits["C2a"]["x"]}[arm])
    rows = read("hartono2021_other_blends.csv")
    for r in rows:
        m.stock = {W: 1000 / 18.01528, AMP: float(r["m_AMP"]), PZ: float(r["m_PZ"])}
        T, a = float(r["T_K"]), float(r["alpha"])
        try:
            r["predicted"] = (
                heat(m, T, a) if r["property"] == "heat" else m.bubble(T, a)[0]["P_kPa"]
            )
            r["status"] = "solved"
        except Exception as e:
            r["status"] = str(e)
    save(f"{arm}_other_blends.csv", rows)


if __name__ == "__main__":
    if sys.argv[1] == "extract":
        extract()
    else:
        evaluate(sys.argv[1])
