"""Morlando 2025 experimental paper, publisher PDF from Zenodo 16992625."""

import re
import subprocess
import hashlib
from pathlib import Path
import sys
import json
from model import HERE, Model, W, AMP, PZ
from evaluate import heat, save
from fit_blend import read

DIGEST = "b9c4b8e2e3cc7c0aedcd947312231541050b3b24025b99c1dd21ae24805b9ad0"
GROUPS = {
    "AMP_total_free": [AMP, "protonated-aminomethylpropanol"],
    "AMP_carb": ["amp-carbamate-anion"],
    "PZ_total_free": [PZ, "piperazinium", "piperazinediium"],
    "PZ_monocarb": ["piperazine-carbamate", "protonated-piperazine-carbamate"],
    "PZ_dicarb": ["piperazine-dicarbamate"],
    "inorganic": ["bicarbonate-anion", "carbonate-anion"],
}


def extract(path):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == DIGEST
    text = subprocess.check_output(["pdftotext", "-layout", path, "-"]).decode()
    rows = []
    for tab in (3, 4, 5):
        marker = re.search(rf"^ *Table {tab}$", text, re.M)
        lines = text[marker.end() :].split("\f")[0].splitlines()
        if tab == 4:
            wa, wp = 0.266, 0.128
        for line in lines:
            mix = re.search(r"(\d+\.\d) mass % AMP \+ (\d+\.\d) mass % PZ$", line)
            if mix:
                wa, wp = [float(i) / 100 for i in mix.groups()]
            temps = list(re.finditer(r"\d{3}\.15 K", line))
            if len(temps) > 1:
                cols = [i.start() for i in temps]
                T = [float(i.group()[:-2]) for i in temps]
                runs = [1] * len(T)
            if not re.match(r"^\s*(?:0(?:\s|\.)|-\s|II Run)", line):
                continue
            if "cols" not in locals():
                continue
            for j, temp in enumerate(T):
                v = line[cols[j] : cols[j + 1] if j + 1 < len(cols) else None].split()
                if not v or v[0] == "-":
                    continue
                if v[:2] == ["II", "Run"]:
                    runs[j] += 1
                    continue
                assert len(v) == (6 if tab == 3 else 4), (tab, v, line)
                fields = [
                    "alpha",
                    "u_alpha",
                    "P_kPa",
                    "pressure_difference_kPa",
                    "minus_dH_kJ_mol_CO2",
                    "u_heat",
                ]
                r = dict(zip(fields, v))
                rows.append(
                    dict(
                        table=tab,
                        page=1 + text[: marker.start()].count("\f"),
                        run=runs[j],
                        T_K=temp,
                        w_AMP=wa,
                        w_PZ=wp,
                        **r,
                        pdf_sha256=DIGEST,
                    )
                )
        del cols
    save("morlando2025_vle_heat.csv", rows)
    segment = text.split("Table 8\nSpeciation data")[1].split(
        "1.5 M AMP + 0.75 M PZ (13.5"
    )[0]
    rows = []
    for line in segment.splitlines():
        v = line.split()
        if len(v) == 8 and all(re.fullmatch(r"[0-9.]+", i) for i in v):
            rows.append(
                dict(
                    zip(["alpha_NMR", "alpha_IC", *GROUPS], v),
                    table=8,
                    T_K=298.15,
                    P_Pa=101325,
                    pdf_sha256=DIGEST,
                )
            )
    assert len(rows) == 8
    save("morlando2025_nmr.csv", rows)


def predict(arm):
    fits = json.loads((HERE / "fits.json").read_text())
    m = Model(*({"C0": [], "C1": fits["C1"]["x"], "C2": fits["C2a"]["x"]}[arm]))

    def stock(wa, wp):
        return {
            W: (1 - wa - wp) / m.b["masses"][W],
            AMP: wa / m.b["masses"][AMP],
            PZ: wp / m.b["masses"][PZ],
        }

    rows = []
    for row in read("morlando2025_vle_heat.csv"):
        T, a = float(row["T_K"]), float(row["alpha"])
        m.stock = stock(float(row["w_AMP"]), float(row["w_PZ"]))
        try:
            v = m.bubble(T, a)[0]
            row.update(pred_P=v["P_kPa"], pred_pCO2=v["pCO2_kPa"], status="solved")
            if row["minus_dH_kJ_mol_CO2"] not in ("", "-"):
                row["pred_heat"] = heat(m, T, a)
        except ValueError as e:
            row["status"] = str(e)
        rows.append(row)
    save(f"{arm}_morlando.csv", rows)
    rows = []
    for row in read("morlando2025_nmr.csv"):
        a = float(row["alpha_NMR"])
        # Fixed liquid pressure, total-amine loading converted to the legacy PZ-site basis.
        m.stock = stock(0.266, 0.128)
        b = (m.stock[AMP] + m.stock[PZ]) / (2 * m.stock[PZ])
        liq = m.liquid
        # The solid probe uses a fixed pressure of 1 bar.
        result, _ = liq.solve(298.15, 0.128, 0.266, b * a)
        x = dict(zip(m.ids, result.phase_mole_fractions(0)))
        for g, ids in GROUPS.items():
            row["pred_" + g] = sum(x[k] for k in ids)
        rows.append(row)
    save(f"{arm}_nmr.csv", rows)


if __name__ == "__main__":
    if sys.argv[1] == "extract":
        extract(sys.argv[2])
    else:
        predict(sys.argv[1])
