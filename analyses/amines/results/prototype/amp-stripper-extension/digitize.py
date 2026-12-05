"""Read Mehdizadeh Fig. 6 vector marker centers from pdftocairo page 6 SVG."""

import csv
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
SHA = "61df70b73e943f5d3ac4a2a3236d4ef422bd3afbff2d9c7cd4504d65e4b1caea"
NUMBER = r"[-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?"
# Axis endpoints read from the SVG line vectors (0 to 1.8, 0 to 200).
LEFT, RIGHT, TOP, BOTTOM = 63.261719, 278.894634, 59.496094, 229.648438


def numbers(text):
    return [float(value) for value in re.findall(NUMBER, text)]


def markers(path):
    series = {313.15: [], 353.15: [], 393.15: [], 322.5: []}
    for item in ET.parse(path).iter():
        if not item.tag.endswith("}path"):
            continue
        stroke, fill = item.get("stroke", ""), item.get("fill", "")
        commands = item.get("d")
        if not commands:
            continue
        if "40.795898%" in fill:
            temperature = 353.15
        elif "82.167053%" in fill:
            temperature = 322.5
        elif "51.306152%" in stroke and fill == "none":
            temperature = 313.15 if " C " in commands else 393.15
        else:
            continue
        coords = numbers(commands)
        if item.get("transform"):
            a,b,c,d,e,f = numbers(item.get("transform"))
        else:
            a,b,c,d,e,f = (1,0,0,1,0,0)
        points = [(a*x+c*y+e,b*x+d*y+f) for x,y in zip(coords[::2], coords[1::2], strict=True)]
        xs, ys = zip(*points, strict=True)
        x, y = (max(xs)+min(xs))/2, (max(ys)+min(ys))/2
        if LEFT < x < RIGHT and TOP < y < BOTTOM and 1 < max(xs)-min(xs) < 4:
            series[temperature].append((x,y))
    series[313.15] = [(x,y) for x,y in series[313.15]
                      if not any(abs(x-u)<0.08 and abs(y-v)<0.08 for u,v in series[353.15])]
    return series


def main(path):
    series = markers(path)
    print({T:len(group) for T,group in series.items()})
    with (HERE/"mehdizadeh-2013-figure6.csv").open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow("id T_K w_AMP alpha minus_dH_kJ_mol basis svg_x svg_y pdf_page pdf_sha256".split())
        for T, group in series.items():
            for i,(x,y) in enumerate(sorted(group), 1):
                arcis = T == 322.5
                writer.writerow([f'{"arcis-2007" if arcis else "mehdizadeh-2013"}:f6:{T}:{i}', T,
                                 .30 if arcis else .25, f"{(x-LEFT)/(RIGHT-LEFT)*1.8:.4f}",
                                 f"{(BOTTOM-y)/(BOTTOM-TOP)*200:.2f}",
                                 "integral flow heat, Arcis subset" if arcis else "differential heat, Mehdizadeh",
                                 f"{x:.5f}", f"{y:.5f}", 6, SHA])


if __name__ == "__main__":
    main(sys.argv[1])
