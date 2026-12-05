"""Tong 2013 Tables 2–3, Imperial repository copy."""

from pathlib import Path
import subprocess
import re
import hashlib
import json
import sys
from model import HERE, Model, AMP, PZ, W
from fit_blend import read
from evaluate import save


def extract(path):
    digest = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    assert digest == "ab03980bd70f588ced5cff199924e2f7d8efdbe918cd93db0cdb487da3db73a4"
    s = subprocess.check_output(["pdftotext", "-layout", path, "-"]).decode()
    rows = []
    for tab in (2, 3):
        after = s.split(f"Table {tab}\nSolubility")[1].split("Standard uncertainties")[
            0
        ]
        for line in after.splitlines():
            if not re.fullmatch(r"[ 0-9.]+", line):
                continue
            for T, left, right in zip(
                [313.2, 333.2, 373.2, 393.2], [0, 51, 102, 149], [51, 102, 149, None]
            ):
                v = line[left:right].split()
                if not v:
                    continue
                assert len(v) == 2
                rows.append(
                    dict(
                        table=tab,
                        page=s.split(f"Table {tab}\nSolubility")[0].count("\f") + 1,
                        T_K=T,
                        P_kPa=v[0],
                        alpha=v[1],
                        w_AMP=0.25 if tab == 2 else 0.2,
                        w_PZ=0.05 if tab == 2 else 0.1,
                        pdf_sha256=digest,
                    )
                )
    assert len(rows) == 99, len(rows)
    save("tong2013.csv", rows)


def predict(arm):
    fits = json.loads((HERE / "fits.json").read_text())
    m = Model(*{"C0": [], "C1": fits["C1"]["x"], "C2": fits["C2a"]["x"]}[arm])
    rows = read("tong2013.csv")
    for r in rows:
        wa, wp = float(r["w_AMP"]), float(r["w_PZ"])
        m.stock = {
            W: (1 - wa - wp) / m.b["masses"][W],
            AMP: wa / m.b["masses"][AMP],
            PZ: wp / m.b["masses"][PZ],
        }
        r["pred_P"] = m.bubble(float(r["T_K"]), float(r["alpha"]))[0]["P_kPa"]
    save(f"{arm}_tong.csv", rows)


if __name__ == "__main__":
    if sys.argv[1] == "extract":
        extract(sys.argv[2])
    else:
        predict(sys.argv[1])
