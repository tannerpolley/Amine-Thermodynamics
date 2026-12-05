"""Extract the printed tables with Poppler layout, retaining printed precision."""

from pathlib import Path
import csv
import re
import hashlib
import subprocess

HERE = Path(__file__).resolve().parent


def write(name, rows):
    with (HERE / name).open("w") as f:
        w = csv.DictWriter(f, rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def source(parent, key):
    (pdf,) = (Path.home() / "Zotero/storage" / key).glob("*.pdf")
    digest = hashlib.sha256(pdf.read_bytes()).hexdigest()
    with (HERE / "sources.csv").open() as f:
        (entry,) = [r for r in csv.DictReader(f) if r["zotero_attachment"] == key]
    assert entry["zotero_parent"] == parent and entry["Zotero_pdf_sha256"] == digest
    return subprocess.check_output(["pdftotext", "-layout", pdf, "-"]).decode(), dict(
        parent=parent,
        attachment=key,
        pdf_sha256=digest,
    )


def main():
    s, meta = source("JJXAM5ET", "MTJ4JDPP")
    rows = []
    for tab, temps, field, expected in [
        (5, [313, 333, 353], "pCO2_kPa", 43),
        (6, [373, 393], "P_kPa", 19),
        (12, [313, 333, 353, 373, 393], "P_kPa", 60),
        (19, [313, 333, 353], "minus_dH_kJ_mol_CO2", 44),
    ]:
        start = re.search(r"^ *Table " + str(tab) + r" *$", s, re.M).end()
        block = s[start:].split("Table " + str(tab + 1))[0].split("\f")[0]
        count = 0
        for line in block.splitlines():
            vals = line.split()
            if len(vals) != 4 * len(temps) or not re.fullmatch(
                "[0-9.≥b -]+", " ".join(vals)
            ):
                continue
            for i, T in enumerate(temps):
                v, u, a, ua = vals[4 * i : 4 * i + 4]
                if v == "-":
                    assert [u, a, ua] == ["-"] * 3
                    continue
                rows.append(
                    dict(
                        table=tab,
                        page=1 + s[:start].count("\f"),
                        T_K=T,
                        alpha=a,
                        property=field,
                        value=v,
                        u=u,
                        u_alpha=ua,
                        **meta,
                    )
                )
                count += 1
        assert count == expected, (tab, count)
    write("hartono2021.csv", rows)
    s, meta = source("5KUR8PRH", "SEPZQIPE")
    start = s.index("Table 9\nTernary")
    rows = []
    for line in s[start:].split("\f")[0].splitlines():
        v = line.split()[:8]
        if len(v) == 8 and all(re.fullmatch(r"\d+\.\d+", x) for x in v):
            rows.append(
                dict(
                    zip("T_C P_kPa x_AMP y_AMP K_AMP x_PZ y_PZ K_PZ".split(), v),
                    table=9,
                    page=1 + s[:start].count("\f"),
                    **meta,
                )
            )
    assert len(rows) == 36
    write("hartono2013.csv", rows)
    with (HERE.parent / "pz-fosbol-sle/fosbol_2011_sle.csv").open() as f:
        rows = [r for r in csv.DictReader(f) if r["table"] == "3"]
    assert len(rows) == 24
    write("fosbol2011.csv", rows)


if __name__ == "__main__":
    main()
