"""Reproduce the DEA source CSVs from the verified PDF and public ThermoML."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
PDF_SHA = "512fc0260b30765506bcfc24d927d15185a9cbc8452713c5ba4adcb0b10e9b65"
XML_SHA = "bcaec6aadca7f0e41f21431438bf936dbe34bc116db2175e56d6ba2de25baa22"
XML_URL = "https://trc.nist.gov/ThermoML/10.1021/je201012e.xml"


def csv_save(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def kennard(pdf):
    assert sha256(pdf.read_bytes()).hexdigest() == PDF_SHA
    extract = subprocess.check_output(["pdftotext", "-layout", str(pdf), "-"], text=True)
    pages = extract.split("\f")
    triples = re.compile(r"^\s*(?:(\d{3})\s+)?(\d+\.\d+)\s+(\d+\.\d+)\s+(0\.\d+)\s*$")
    rows = []
    for table, page, left, right, wt in (
        ("III", 2, 72, None, 10), ("IV", 3, 0, 65, 20), ("V", 3, 65, None, 30),
    ):
        count, temperature = 0, None
        page_text = pages[page-1]
        for line in page_text.splitlines():
            match = triples.fullmatch(line[left:right])
            if match is None:
                continue
            t, pressure, partial, loading = match.groups()
            temperature = t or temperature
            assert temperature
            count += 1
            rows.append(dict(
                source_key="KennardMeisen1984", zotero_parent="8HW4ATXJ",
                pdf_attachment="MG4J7ISU", source_pdf_sha256=PDF_SHA, table=table,
                pdf_page=page, printed_page=308+page, source_row=count, DEA_wt_percent=wt,
                T_C=temperature, total_pressure_kPa=pressure, p_CO2_kPa=partial,
                loading_g_CO2_per_g_DEA=loading,
            ))
        assert count == 52, (table, count)
    return rows


def arcis(xml):
    assert sha256(xml.read_bytes()).hexdigest() == XML_SHA
    root = ET.parse(xml).getroot()
    for node in root.iter():
        node.tag = node.tag.split("}")[-1]
    rows, density = [], []
    for dataset in root.findall("PureOrMixtureData"):
        number = dataset.findtext("nPureOrMixtureDataNumber")
        wt = dataset.findtext("Constraint/nConstraintValue")
        for i, row in enumerate(dataset.findall("NumValues"), 1):
            v = {n.findtext("nVarNumber"): n.findtext("nVarValue") for n in row.findall("VariableValue")}
            common = dict(source_key="Arcis2012", doi="10.1021/je201012e", source_url=XML_URL,
                          source_xml_sha256=XML_SHA, thermoml_dataset=number, source_row=i, T_K=v["1"], P_kPa=v["2"])
            prop = row.find("PropertyValue")
            value = prop.findtext("nPropValue")
            uncertainty = prop.findtext("CombinedUncertainty/nCombExpandUncertValue")
            if number == "1":
                density.append(dict(common, DEA_mass_fraction=v["3"], density_kg_m3=value,
                                    expanded_uncertainty_kg_m3=uncertainty))
            else:
                rows.append(dict(common, DEA_mass_fraction=wt, thermoml_CO2_value=v["3"],
                                 positive_heat_release_kJ_mol_CO2=value,
                                 expanded_uncertainty_kJ_mol_CO2=uncertainty))
    assert len(rows) == 265 and len(density) == 12
    return rows, density


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kennard_pdf", type=Path)
    parser.add_argument("arcis_xml", type=Path)
    args = parser.parse_args()
    csv_save(HERE / "KennardMeisen1984_TablesIII-V.csv", kennard(args.kennard_pdf))
    heat, rho = arcis(args.arcis_xml)
    csv_save(HERE / "Arcis2012_ThermoML_heat.csv", heat)
    csv_save(HERE / "Arcis2012_ThermoML_density.csv", rho)
