"""Transcribed VLE inputs. Run directly to write the source CSVs."""

from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
KAMPS_SHA = "a6538ac98dd5b5442a9620389ce16f6e9ed40a1e74f7a71c999671f69d0a3c8d"
DERKS_SHA = "7e2a237777029425322857f177279627a6195d2663c45fce496a20e1f19d1476"
BISHNOI_SHA = "d09171eb56dae09ec33aaf9bb79bab94e3afd0268bdd232847e6c1ca0da2b785"
CHOI_SHA = "a2e4d2f65ea9d7e8ced9d4642f368f2e643e20652b198053bb889880a8bab62d"
BISHNOI = [
    (313, ".027:33 .061:115 .073:236 .089:367 .140:1140 .140:1335 .188:2550 .285:7480"),
    (343, ".006:34 .014:241 .020:491 .046:780 .093:3600"),
]
# Loading:CO2 partial pressure in kPa:uncertainty as printed, by MEA wt% and K.
CHOI = {
    (9, 323.15): ".122:1.053:.00275 .267:2.520:.00700 .403:5.674:.00448 .544:18.998:.00679 "
                ".655:78.580:.01068 .707:165.705:.01930 .738:249.113:.01550 .782:333.458:.00234",
    (9, 373.15): ".115:3.291:.00349 .223:15.819:.00529 .314:43.204:.00506 .393:85.695:.00358 "
                ".441:135.429:.00645 .488:210.491:.00574 .520:278.752:.00646",
    (9, 383.15): ".072:8.298:.00224 .138:10.695:.00488 .215:25.518:.00778 .282:51.833:.00717 "
                ".335:87.987:.00499 .389:137.389:.01241 .434:206.959:.01336",
    (15, 323.15): ".125:1.462:.00352 .265:2.899:.00313 .404:5.773:.00272 .553:23.870:.00364 "
                 ".654:112.879:.00670 .707:221.564:.03287 .742:330.253:.00892",
    (15, 373.15): ".119:2.996:.00240 .223:7.932:.00790 .326:23.761:.00837 .406:59.633:.00683 "
                 ".468:121.145:.01004 .508:187.923:.00373 .539:262.828:.00389",
    (15, 383.15): ".028:.493:.00341 .086:1.416:.00697 .164:2.830:.00448 .217:8.406:.01261 "
                 ".286:26.939:.00731 .362:68.920:.00876 .420:136.063:.01795 .462:235.450:.03738 .487:283.037:.00468",
    (21, 323.15): ".144:1.515:.00152 .280:2.469:.00374 .425:7.081:.00430 .553:35.648:.00871 "
                 ".643:130.261:.02285 .675:204.046:.01258 .697:277.018:.00700 .717:332.567:.00494",
    (21, 373.15): ".095:.025:.00514 .184:3.174:.00560 .276:10.467:.00626 .357:28.644:.00530 "
                 ".417:61.907:.00668 .468:130.771:.00903 .502:215.646:.01102",
    (21, 383.15): ".048:.395:.00487 .128:1.709:.00524 .223:8.548:.01109 .307:28.024:.02548 "
                 ".376:60.807:.01200 .440:154.996:.00543 .470:237.552:.00674 .498:302.979:.02154",
}
KAMPS = """
2.526 0.1807
2.826 0.2896
3.347 0.7345
3.817 1.929
3.977 2.496
4.054 2.768
4.198 4.050
4.347 5.375
4.399 5.773
4.478 6.400
"""
# Printed reading order within each half of a table. A dash marks a blank
# pressure cell. Retain the suspicious 0.838 exactly as printed in Table 8.7.
DERKS = [
    ("8.6", 177, 313, 4.0, 0.6,
     ".062:- .123:.72 .126:.90 .178:2.07 .189:2.70 .232:4.36 .250:5.24 .283:7.00 "
     ".284:7.33 .310:9.38 .312:8.65 .327:12.6 .339:12.8 .426:25.3 .498:39.0 .504:39.0 "
     ".568:58.4 .578:60.4 .621:78.5 .632:80.0 .638:89.7"),
    ("8.7", 178, 303, 2.8, 0.7,
     ".042:- .838:- .124:- .169:- .208:.51 .252:.96 .303:1.75 .348:2.61 .399:4.16 .435:5.23 "
     ".468:6.80 .513:8.65 .537:10.2 .518:9.4 .523:10.7 .573:15.2 .664:25.7 .681:36.1 .689:32.1 "
     ".708:38.9 .758:56.4 .790:73.7 .784:70.4 .818:93.8 .815:96.9 .837:100.1"),
    ("8.8", 178, 323, 2.8, 0.7,
     ".0633:- .127:.68 .155:1.05 .190:2.00 .233:3.19 .255:4.68 .310:6.99 .323:8.37 "
     ".418:19.7 .483:32.8 .541:45.8 .584:60.3 .610:69.5 .636:84.0 .657:94.5"),
    ("8.9", 179, 298, 0.5, 1.5,
     ".112:- .177:- .278:- .328:- .436:- .502:.25 .640:1.02 .675:1.55 .807:7.15 .826:9.02 "
     ".843:10.6 .906:26.8 .909:29.1 .943:53.7 .965:81.1 .967:80.1 .978:102 .984:110"),
    ("8.10", 179, 313, 0.5, 1.5,
     ".0948:- .184:- .281:- .369:- .4645:.45 .555:1.38 .649:3.76 .740:9.24 .843:- .731:8.1 "
     ".749:9.7 .817:20.1 .865:36.9 .870:38.8 .900:59.2 .906:64.1 .921:79.8 .923:80.8 .934:96.0 .936:98.8"),
]


def write_sources():
    kamps = [
        dict(source="Kamps 2003", doi="10.1002/aic.690491019", zotero_parent="H7EYIXSK", pdf_attachment="VSVC3FEB",
             pdf_sha256=KAMPS_SHA, table=4, printed_page=2667, pdf_page=6, row=i,
             T_K=353.14, MDEA_mol_per_kg_water=1.975, PZ_mol_per_kg_water=1.966,
             CO2_mol_per_kg_water=a, total_pressure_MPa=p)
        for i, (a, p) in enumerate((line.split() for line in KAMPS.strip().splitlines()), 1)
    ]
    derks = []
    for table, page, temp, mdea, pz, pairs in DERKS:
        for i, pair in enumerate(pairs.split(), 1):
            a, p = pair.split(":")
            derks.append(dict(source="Derks 2006 thesis", pdf_sha256=DERKS_SHA, table=table,
                              printed_page=page, row=i, T_K=temp, MDEA_mol_L=mdea, PZ_mol_L=pz,
                              alpha=a, p_CO2_kPa="" if p == "-" else p,
                              pressure_status="unreported" if p == "-" else "measured"))
    bishnoi = []
    for temp, pairs in BISHNOI:
        for i, pair in enumerate(pairs.split(), 1):
            a, p = pair.split(":")
            bishnoi.append(dict(source="Bishnoi 2000 thesis", pdf_sha256=BISHNOI_SHA, table="5.7",
                                printed_page=116, pdf_page=139, row=i, T_K=temp, MDEA_mol_L=4.0,
                                PZ_mol_L=.6, alpha=a, p_CO2_Pa=p, relative_pressure_uncertainty=.30,
                                relative_loading_uncertainty=.05))
    choi = []
    for (mea, T), values in CHOI.items():
        for i, entry in enumerate(values.split(), 1):
            alpha, p, uncertainty = entry.split(":")
            choi.append(dict(source="Choi 2020", doi="10.1021/acsomega.0c04046", zotero_parent="9EXHA4ZC",
                             pdf_attachment="Q3FE7CT8", pdf_sha256=CHOI_SHA, printed_page=28743, pdf_page=6,
                             table=3, row=i, MEA_wt_percent=mea, AMP_wt_percent=30-mea, T_K=T, alpha=alpha,
                             p_CO2_kPa=p, uncertainty_as_printed=uncertainty))
    assert (len(kamps), len(derks), sum(bool(r["p_CO2_kPa"]) for r in derks),
            len(bishnoi), len(choi)) == (10, 100, 84, 13, 68)
    for name, rows in (("kamps_table4.csv", kamps), ("derks_vle.csv", derks),
                       ("bishnoi_table57.csv", bishnoi), ("choi_table3.csv", choi)):
        with (HERE / name).open("w", newline="", encoding="utf8") as stream:
            writer = csv.DictWriter(stream, list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    write_sources()
