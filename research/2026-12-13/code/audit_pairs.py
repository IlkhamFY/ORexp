"""Same-sign measured mirrors: AI audit, public ORexp v0.3. No label changes.

python code/audit_pairs.py                   # derive candidates and attach AI readings
python code/audit_pairs.py --check-sources   # also verify PMC metadata and PDF marks

Page numbers are one-based PDF indices. NOTES and CASES are fixed AI readings,
not automatic judgments. Reinspect the cited pages to evaluate attribution.
"""
import argparse
import hashlib
import json
import os
import re
import unicodedata
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

DATA = Path(os.environ.get("OREXP_DATA", "cache/release")) / "data"
KEY = ["inchikey", "solvent"]
S3 = "https://pmc-oa-opendata.s3.amazonaws.com/"

# Supporting files cited below, in addition to each version's main PDF.
SI = {
    "PMC11085448": "molecules-29-01926-s001.zip",
    "PMC12198953": "RA-015-D5RA02485D-s001.zip",
    "PMC12340959": "ol5c02110_si_001.pdf",
    "PMC12973293": "jo5c02582_si_003.pdf",
    "PMC12464761": "oc5c01067_si_001.pdf",
    "PMC12215956": "SC-016-D5SC02606G-s001.pdf",
    "PMC11339977": "SC-015-D4SC03315A-s001.pdf",
    "PMC8157646": "SC-011-C9SC06342K-s001.pdf",
    "PMC9570967": "molecules-27-06455-s001.zip",
    "PMC8464940": "molecules-26-05459-s001.zip",
    "PMC7180638": "molecules-25-01498-s001.pdf",
}

# Record -> (value page, object of the printed measurement, evidence locator).
# No passages, source diagrams or spectra are distributed.
NOTES = {
    "OR3ec210cd25c6": (21, "20 (RRR)", "Scheme 8 p8; SI p14 Fig S13"),
    "ORc50a6d3dccd0": (21, "21 (SSS)", "Scheme 8 p8; SI p14 Fig S13"),
    "OR951b99c97bb8": (8, "2e (3S,4S)", "Table 2 p4; SI DOCX Fig S49 right"),
    "ORa5e8ec2818d3": (9, "2e (3R,4R)", "Heading p8; Table 2 p4; SI DOCX Fig S50 right"),
    "OR1a612b72084a": (8, "2d (3R,4S)", "Table 2 p4; SI DOCX Fig S46 left"),
    "OR8cfbcf10a817": (8, "2d (3S,4R)", "Table 2 p4; SI DOCX Fig S47 left"),
    "OR10d0c77972df": (45, "7v (1R,2R), 72% ee", "SI pp7,45; 7v assignment via rotation comparison"),
    "ORf2ab48efab96": (50, "7aa (1R,2R), 85% ee", "SI pp49-50; heading and drawing p49"),
    "ORe8ac51e3d311": (7, "2a (1S,2S), 52% ee", "Table 2 p3; Scheme 2 p7; p5 crystal is 3f"),
    "OR099cba26cbde": (28, "2aa (S), 97% ee", "SI p28; OH solid; positive by unsigned convention"),
    "OR1a92027646a1": (24, "2s (R), 84% ee", "SI p24; OH dashed; reference 9 concerns NMR"),
    "ORbc15d924a76a": (8, "(R)-15, 94% ee", "p8; separate comparison -33.2 is literature, not used"),
    "ORbececee003c6": (23, "3d, heading (2S,3R)", "SI p23 top; Table 2 p4; ester below is distinct"),
    "OR35efb1cf15b7": (25, "3o, heading (2R,3S)", "SI p25; Table 2 p3; ester 4o is distinct"),
    "OR3c7bae7bbbed": (7, "3d, L-Arg / D-Trp, HCl", "Section 3.1.7; Scheme 1 p3"),
    "ORf638abdfc035": (7, "3c, D-Arg / L-Trp, HCl", "Section 3.1.6; Scheme 1 p3"),
    "OR1eff58e5beda": (7, "L1 (R,S,S)", "SI p7 lower L1; main pp3-4 for BINOL axis"),
    "ORc8616b380f28": (8, "L1 (R,R,R)", "SI p8 upper L1; main pp3-4 for BINOL axis"),
    "OR6b1faae67f2e": (13, "3a, DERA scale-up, not 36", "p13 left, last paragraph; Table 1 p4 note e"),
    "ORa7ee53cb8fef": (13, "29/30 (77:23), not 34", "p13 left after 34, before amination; Table 3 p7"),
    "OR512a8393a67a": (21, "15 (1S,5R,9R)", "Heading p20; Scheme 4 p5; SI p10"),
    "OR3fe6393b2722": (19, "9 (1R,5S,9S)", "Scheme 3 p4; SI p6"),
    "OR57833ee7bf76": (5, "2-epi-3a (2S,3R,4R,5R), not 3a", "Section 4.2 p5; Fig 2b p4; SI p2"),
    "ORbac6e495bbf4": (14, "A-6 (2S,3S,4S,5S)", "Section 3.3.3 p14; Scheme 2 p4; SI p46"),
}

# Distinguish issues affecting the comparison itself from secondary artwork
# discrepancies, which alone cannot identify the sample used for polarimetry.
CASES = {
    "BDMMYSMECMALSB": ("unresolved",
        "Distinct preparations, concentrations and masses found. Scheme 8 inverts the NH2 wedge "
        "and bridges; both SI Fig S13 icons show solid NH2 and dashed bridges.",
        "Reconcile SI artwork with Scheme 8. A shared NMR panel does not verify duplicated rotation."),
    "DTUIBHMZCLKCBG": ("unresolved",
        "Two explicit negatives for 2e at identical reported conditions. Separate yields in Table 2. "
        "HPLC icons S49 and S50 reverse the configurations in their labels but remain mirrors.",
        "Check SI legends and raw signed readings; a label swap alone preserves same sign."),
    "GTJAOYZAMZKAOM": ("unresolved",
        "Both 2d magnitudes lack an explicit sign. HPLC icons S46 and S47 both dash the OH, "
        "unlike the mirror pair implied by the headings. Table 2 gives separate yields.",
        "Check missing signs and SI legend against original readings; do not infer a minus."),
    "HAXMSZUGTNSCIJ": ("unresolved",
        "Two RR entries (+35 and +30) versus SS (+110.8), all c 1, 25 vs 20 C. "
        "7v assignment uses rotation comparison; the SS paper reports crystallography for another product.",
        "Independent absolute assignments and matched polarimetry are needed."),
    "JAAJQSRLGAYGKZ": ("unresolved",
        "The R unit combines opposite signs (+130.13 and -36.5). Its +46.815 is an aggregate, "
        "not a measured rotation. The S entry is unsigned 31.2.",
        "Review the conflicting R measurements before using this as a physical mirror test."),
    "KDFILLYLRZUGLR": ("source_name_drawing_conflict",
        "Both SI drawings and both main Table 2 drawings show the same wedges (2R,3S). "
        "Only 3d's SI heading differs. SI p82 compares 3a, not 3d.",
        "Check 3d identity. A heading inversion is plausible, not proof of the measured configuration."),
    "ORIZVTMUUCSZSH": ("unresolved",
        "Two small positives for separately prepared hydrochlorides. Opposite signs in Table 1 "
        "are for cyclized products 5c and 5d, not these intermediates.",
        "Check precision and repeat readings; small magnitude alone cannot identify a cause."),
    "QRLNFSVQCZPRCS": ("unencoded_axis",
        "Both L1 labels retain the R BINOL axis. Only the two oxazoline centres invert. "
        "The graphs encode those centres, not the axis. The reported compounds are diastereomers.",
        "Review axial encoding; do not interpret this as an experimental mirror pair."),
    "UDVPDDAIPDEMDZ": ("attribution",
        "34 and 36 occur before new headers. The +2.8 belongs to an aldol mixture and +4.6 to 3a; "
        "Table 1 independently places +4.6 with 3a.",
        "Review both links; do not assign mixture rotation to a single stereoisomer."),
    "VYLFPTUCOJRQKZ": ("unresolved",
        "Opposite wedges, distinct concentrations. Both entries describe HCl salts before rotation; "
        "SI NMR panels label HCl. Methods p17 default to free base unless noted.",
        "Confirm material form and measurement logs; near agreement does not establish duplication."),
    "YHUNYXUAKIZHJS": ("attribution",
        "The minor epimer carries -4.7 at c 0.85. The preceding major 3a carries +23.6 at c 0.2 "
        "in the same solvent, opposite in sign to A-6.",
        "Review the epimer link. Do not change the value while retaining the wrong concentration."),
}


def mirror(smiles):
    """Match scripts/benchmark/common.py: invert all assigned tetrahedral tags."""
    mol = Chem.MolFromSmiles(smiles)
    for atom in mol.GetAtoms():
        if atom.GetChiralTag() in (Chem.ChiralType.CHI_TETRAHEDRAL_CW,
                                   Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            atom.InvertChirality()
    return Chem.MolToSmiles(mol)


def flagged_members():
    u = pd.read_parquet(DATA / "orexp_benchmark_units.parquet")
    u = u.loc[~u.withheld & u.value.notna()].copy()
    assert u.sign.eq(u.value.gt(0)).all()
    assert not u.duplicated(KEY).any() and not u.duplicated(["smiles", "solvent"]).any()
    u["mirror"] = u.smiles.map(mirror)
    joined = u.merge(u, left_on=["mirror", "solvent"], right_on=["smiles", "solvent"],
                     suffixes=("_a", "_b"))
    joined = joined[joined.inchikey_a != joined.inchikey_b]
    assert joined.mirror_b.eq(joined.smiles_a).all()
    pairs = joined[joined.inchikey_a < joined.inchikey_b]
    assert pairs.ik_block1_a.eq(pairs.ik_block1_b).all()
    assert not ((pairs.value_a == 0) | (pairs.value_b == 0)).any()
    flagged = pairs[pairs.sign_a == pairs.sign_b]
    print("[VERIFIED] valued, mirrors, opposite, same, same-sign within benchmark article:",
          len(u), len(pairs), len(pairs) - len(flagged), len(flagged),
          flagged.article_a.eq(flagged.article_b).sum())

    members = []
    for pair in flagged.itertuples():
        for side in ("a", "b"):
            members.append(dict(pair=pair.ik_block1_a, solvent=pair.solvent, side=side,
                                inchikey=getattr(pair, "inchikey_" + side),
                                unit_value=getattr(pair, "value_" + side)))
    members = pd.DataFrame(members)
    link = pd.read_parquet(DATA / "orexp_benchmark_unit_records.parquet")
    rows = members.merge(link, how="left", on=KEY, validate="one_to_many")
    assert not rows.withheld.any() and rows.record_id.notna().all()
    fields = list(link.columns.drop("withheld")) + [
        "tier", "wavelength_nm", "source_part", "licence", "temperature_C",
        "sign_explicit", "concentration", "concentration_unit", "compound_label", "smiles",
    ]
    records = pd.concat([pd.read_parquet(DATA / f"orexp_{part}.parquet", columns=fields)
                         for part in ("commercial", "non_commercial")])
    rows = rows.merge(records, how="left", on=list(link.columns.drop("withheld")),
                      validate="one_to_one")
    assert rows.tier.eq("A").all() and rows.wavelength_nm.eq(589).all()
    assert np.allclose(rows.groupby(KEY).value_deg.transform("median"), rows.unit_value)
    assert set(rows.record_id) == NOTES.keys() and set(rows.pair) == CASES.keys()
    return rows.sort_values(["pair", "solvent", "side", "record_id"])


def check_wedges(row):
    """Compare six AI transcriptions with the released stereo, not sample identity.

    Positions describe only the local cyclic order in the cited figures (+y up).
    Atom indices refer to the v0.3 record SMILES. No picture recognition or
    inference from the rotation sign. Each selected centre has an implicit H.
    """
    legends = {  # (OH solid, aryl solid), Figs S46, S47, S49 and S50 respectively
        "OR1a612b72084a": (False, False),
        "OR8cfbcf10a817": (False, True),
        "OR951b99c97bb8": (True, False),
        "ORa5e8ec2818d3": (False, True),
    }
    if row.record_id in legends:
        oh, aryl = legends[row.record_id]
        xy = {9: (-1, 0), 10: (0, 1), 11: (0, 2), 12: (1, 0), 13: (2, 1), 20: (1, -1)}
        wedges = [(10, 11, oh), (12, 13, aryl)]
        centres = [12, 10]  # C3, C4
    elif row.pair == "KDFILLYLRZUGLR":  # 3d and 3o: solid amine, dashed aryl
        xy = {11: (-1, 1), 10: (0, 0), 20: (0, -1), 2: (1, 1), 3: (1, 2), 1: (2, 0)}
        wedges = [(10, 20, True), (2, 3, False)]
        centres = [10, 2]  # C2, C3
    else:
        return "", ""

    mol = Chem.MolFromSmiles(row.smiles)

    def cip():
        rdCIPLabeler.AssignCIPLabels(mol)
        return ",".join(mol.GetAtomWithIdx(i).GetProp("_CIPCode") for i in centres)

    encoded = cip()
    Chem.RemoveStereochemistry(mol)
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(False)
    for i, (x, y) in xy.items():
        conf.SetAtomPosition(i, (x, y, 0))
    mol.AddConformer(conf)
    for i, j, solid in wedges:
        bond = mol.GetBondBetweenAtoms(i, j)
        assert bond.GetBeginAtomIdx() == i
        bond.SetBondDir(Chem.BondDir.BEGINWEDGE if solid else Chem.BondDir.BEGINDASH)
    Chem.AssignChiralTypesFromBondDirs(mol)
    return encoded, cip()


def evidence(rows):
    out = []
    for row in rows.itertuples():
        version = row.pmcid + (".2" if row.pmcid == "PMC12215956" else ".1")
        folder = S3 + version + "/"
        main = folder + version + ".pdf"
        si = folder + SI[row.pmcid] if row.pmcid in SI else ""
        page, role, locator = NOTES[row.record_id]
        encoded, drawn = check_wedges(row)
        if row.pair == "QRLNFSVQCZPRCS":
            mol = Chem.MolFromSmiles(row.smiles)
            assert len(Chem.FindMolChiralCenters(mol)) == 2
            assert all(b.GetStereo() == Chem.BondStereo.STEREONONE for b in mol.GetBonds())
        out.append({
            "status": "[VERIFIED] AI audit", "pair": row.pair, "side": row.side,
            "inchikey": row.inchikey, "solvent": row.solvent, "unit_value": row.unit_value,
            "record_id": row.record_id, "pmcid": row.pmcid, "doi": row.doi,
            "article_licence": row.licence, "release_label": row.compound_label,
            "value_deg": row.value_deg, "sign_explicit": row.sign_explicit,
            "temperature_C": row.temperature_C, "concentration": row.concentration,
            "concentration_unit": row.concentration_unit,
            "source_part": row.source_part, "value_pdf_page": page, "source_role": role,
            "attribution_mismatch": row.record_id in {"OR6b1faae67f2e", "ORa7ee53cb8fef", "OR57833ee7bf76"},
            "context": locator, "encoded_CIP_by_locant": encoded, "figure_CIP_by_locant": drawn,
            "metadata_url": folder + version + ".json", "main_url": main, "si_url": si,
        })
    return pd.DataFrame(out)


def verify_sources(records):
    """Optional independent mark check. Download to memory only, not the repo."""
    import pymupdf

    def get(url):
        with urlopen(url, timeout=120) as response:
            return response.read()

    mark = re.compile(r"([+-]?\d+(?:\.\d+)?)[°◦]?\(c=?(\d+(?:\.\d+)?)")
    for pmcid, group in records.groupby("pmcid"):
        first = group.iloc[0]
        doc = json.loads(get(first.metadata_url))
        assert doc["is_pmc_openaccess"] and doc["pmcid"] == pmcid
        assert group.article_licence.eq(doc["license_code"]).all()
        assert group.doi.str.lower().eq(doc["doi"].lower()).all()
        files = [doc["pdf_url"], *doc["media_urls"]]
        checksums = dict(path.replace("s3://pmc-oa-opendata/", S3).split("?md5=")
                         for path in files if "?md5=" in path)
        for url in filter(None, (first.main_url, first.si_url)):
            payload = get(url)
            assert hashlib.md5(payload, usedforsecurity=False).hexdigest() == checksums[url], url
            relevant = group[group.source_part == ("main" if url == first.main_url else "si")]
            if relevant.empty:
                continue
            with pymupdf.open(stream=payload, filetype="pdf") as pdf:
                for r in relevant.itertuples():
                    text = pdf[r.value_pdf_page - 1].get_text()
                    text = "".join(unicodedata.normalize("NFKC", text).split())
                    text = text.replace("−", "-").replace("–", "-")
                    marks = [(float(v), v.startswith(("+", "-")), float(c))
                             for v, c in mark.findall(text)]
                    assert (r.value_deg, r.sign_explicit, r.concentration) in marks, r.record_id
                    if pmcid == "PMC6813633":
                        order = ["(34)", "77:23", "+2.8(c", "(36)", "(3a)", "+4.6(c"]
                        positions = [text.index(key) for key in order]
                        assert positions == sorted(positions)
                    if pmcid == "PMC8464940":
                        assert (text.index("(3a):") < text.index("+23.6(c0.2") <
                                text.index("(2-epi-3a):") < text.index("-4.7(c0.85"))
    print("[VERIFIED] PMC metadata, files and value/sign/concentration marks:",
          records.pmcid.nunique(), "articles,", len(records), "records")


def summarize(records):
    out = []
    for key, group in records.groupby("pair"):
        a, b = group[group.side == "a"], group[group.side == "b"]
        decision, basis, review = CASES[key]
        out.append({
            "status": "[VERIFIED] AI audit", "pair": key, "solvent": group.solvent.iloc[0],
            "pmcid_a": ";".join(a.pmcid), "pmcid_b": ";".join(b.pmcid),
            "records_a": ";".join(a.record_id), "records_b": ";".join(b.record_id),
            "unit_value_a": a.unit_value.iloc[0], "unit_value_b": b.unit_value.iloc[0],
            "one_article": group.pmcid.nunique() == 1,
            "finding": decision, "basis": basis, "review_only": "[HYPOTHESIS] " + review,
        })
    return pd.DataFrame(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-sources", action="store_true",
                        help="Check the original PMC OA objects in memory (requires PyMuPDF)")
    args = parser.parse_args()
    detail = evidence(flagged_members())
    if args.check_sources:
        verify_sources(detail)
    cases = summarize(detail)
    one = cases[cases.one_article]
    print("[VERIFIED] records, articles, within-article pairs, distinct articles for within-article pairs:",
          len(detail), detail.pmcid.nunique(), len(one), one.pmcid_a.nunique())
    print("[VERIFIED] article licences:",
          detail.drop_duplicates("pmcid").article_licence.value_counts().to_dict())
    print("[VERIFIED] record locations:", detail.source_part.value_counts().to_dict())
    print("[VERIFIED] AI audit findings:", cases.finding.value_counts().to_dict(),
          "records with mismatched attribution:", detail.attribution_mismatch.sum())
    drawing = detail[detail.figure_CIP_by_locant != ""]
    print("[VERIFIED] selected figure checks, differing CIP:",
          len(drawing), drawing.figure_CIP_by_locant.ne(drawing.encoded_CIP_by_locant).sum())
    Path("audit").mkdir(exist_ok=True)
    detail.to_csv("audit/same_sign_pair_evidence.csv", index=False)
    cases.to_csv("audit/same_sign_pairs.csv", index=False)
