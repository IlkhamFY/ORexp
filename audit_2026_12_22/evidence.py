"""Independent mass evidence for a candidate structure: HRMS / elemental-analysis formulas and m/z values printed in the
same compound entry of the article. Nothing here looks at the compound name."""
import re
from functools import lru_cache
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from rdkit.Chem import Descriptors

MONO = {"H": 1.00782503207, "D": 2.0141017778, "Li": 7.01600455, "B": 11.0093054, "C": 12.0, "N": 14.0030740048,
        "O": 15.99491461956, "F": 18.99840322, "Na": 22.9897692809, "Mg": 23.9850417, "Al": 26.98153863, "Si": 27.9769265325,
        "P": 30.97376163, "S": 31.972071, "Cl": 34.96885268, "K": 38.96370668, "Ti": 47.9479463, "Cr": 51.9405075,
        "Mn": 54.9380451, "Fe": 55.9349375, "Co": 58.933195, "Ni": 57.9353429, "Cu": 62.9295975, "Zn": 63.9291422,
        "Ge": 73.9211778, "As": 74.9215965, "Se": 79.9165213, "Br": 78.9183371, "Zr": 89.9047044, "Mo": 97.9054082,
        "Ru": 101.9043493, "Rh": 102.905504, "Pd": 105.903486, "Ag": 106.905097, "Sn": 119.9021947, "Te": 129.9062244,
        "I": 126.904473, "Cs": 132.905451933, "W": 183.9509312, "Ir": 192.9629264, "Pt": 194.9647911, "Au": 196.9665687,
        "Hg": 201.970643}
ELECTRON = 0.00054857990946
_EL = "Na|Li|Si|Cl|Br|Se|Sn|Cs|Ag|Au|Pt|Pd|Ru|Rh|Ir|Fe|Co|Ni|Cu|Zn|Mg|Al|Ti|Cr|Mn|Ge|As|Zr|Mo|Te|Hg|H|B|C|N|O|F|P|S|K|I|W|D"
FORMULA = re.compile(r"(?<![A-Za-z0-9])\[?\(?C\s?(\d{1,3})\s?H\s?(\d{1,3})((?:\s?,?\s?(?:" + _EL + r")(?![a-z])(?:\s?\d{1,3}(?!\d*\.\d|\d))?)*)")
_TOK = re.compile(r"(" + _EL + r")(?![a-z])\s?(\d{0,3})")

# adduct -> (formula change, charge)
ADDUCTS = {
    "M+H": ({"H": 1}, 1), "M+Na": ({"Na": 1}, 1), "M+K": ({"K": 1}, 1), "M+NH4": ({"N": 1, "H": 4}, 1), "M+Li": ({"Li": 1}, 1),
    "M-H": ({"H": -1}, -1), "M+Cl": ({"Cl": 1}, -1), "M+HCOO": ({"C": 1, "H": 1, "O": 2}, -1),
    "M+CH3COO": ({"C": 2, "H": 3, "O": 2}, -1), "M": ({}, 1), "M+2H": ({"H": 2}, 2), "M+2Na": ({"Na": 2}, 2),
    "M+H+Na": ({"H": 1, "Na": 1}, 2), "M-H+2Na": ({"H": -1, "Na": 2}, 1), "M+Cs": ({"Cs": 1}, 1), "M+Ag": ({"Ag": 1}, 1),
    "M-2H": ({"H": -2}, -2), "M+H-H2O": ({"H": -1, "O": -1}, 1), "M-OH": ({"H": -1, "O": -1}, 1),
    "M+Na-H2O": ({"H": -2, "O": -1, "Na": 1}, 1), "M+3H": ({"H": 3}, 3),
    "M-H2O": ({"H": -2, "O": -1}, 1), "M-CH3": ({"C": -1, "H": -3}, 1), "M-tBu+2H": ({"C": -4, "H": -7}, 1), "M-Boc+2H": ({"C": -5, "H": -7, "O": -2}, 1),
}
_ADD_RX = [
    ("M+H-H2O", r"M\s?\+\s?H\s?-\s?H\s?2\s?O|M\s?-\s?H\s?2\s?O\s?\+\s?H"), ("M+Na-H2O", r"M\s?\+\s?Na\s?-\s?H\s?2\s?O|M\s?-\s?H\s?2\s?O\s?\+\s?Na"),
    ("M-tBu+2H", r"M\s?-\s?(?:t-?Bu|C4H8)\s?\+\s?(?:2\s?)?H"), ("M-Boc+2H", r"M\s?-\s?(?:Boc|C5H8O2)\s?\+\s?(?:2\s?)?H"),
    ("M-H2O", r"M\s?-\s?H\s?2\s?O"), ("M-CH3", r"M\s?-\s?(?:CH3|Me)\b"), ("M-OH", r"M\s?-\s?OH"), ("M-H+2Na", r"M\s?-\s?H\s?\+\s?2\s?Na|M\s?\+\s?2\s?Na\s?-\s?H"), ("M+H+Na", r"M\s?\+\s?H\s?\+\s?Na|M\s?\+\s?Na\s?\+\s?H\b"),
    ("M+2Na", r"M\s?\+\s?2\s?Na"), ("M+3H", r"M\s?\+\s?3\s?H"), ("M+2H", r"M\s?\+\s?2\s?H"), ("M-2H", r"M\s?-\s?2\s?H"),
    ("M+NH4", r"M\s?\+\s?N\s?H\s?4"), ("M+Na", r"M\s?\+\s?Na|MNa\s?\+"), ("M+HCOO", r"M\s?\+\s?(?:HCOO|HCO2|CHO2|COOH|CO2H|FA\s?-\s?H)"),
    ("M+CH3COO", r"M\s?\+\s?(?:CH3COO|OAc|CH3CO2|AcO|C2H3O2)"), ("M+K", r"M\s?\+\s?K"), ("M+Li", r"M\s?\+\s?Li"), ("M+Cs", r"M\s?\+\s?Cs"),
    ("M+Ag", r"M\s?\+\s?Ag"), ("M+Cl", r"M\s?\+\s?Cl"), ("M+H", r"M\s?\+\s?H(?![\w]*\d)|MH\s?\+|M\s?\+\s?1\b"), ("M-H", r"M\s?-\s?H(?!\s?2\s?O)|M\s?-\s?1\b"),
    ("M", r"\[\s?M\s?\]|\[?M\s?[•·.]?\s?\+\s?[•·.]?(?=[\s,:;)\]])|\(M\+?\)"),
]
_ADD_RX = [(k, re.compile(v)) for k, v in _ADD_RX]


def parse_formula(text):
    """All C/H-containing formulas in `text` as (dict, start, end)."""
    out = []
    t = re.sub(r"(?<=[A-Za-z0-9\s])(?:79|81)\s?(?=Br)|(?<=[A-Za-z0-9\s])(?:35|37)\s?(?=Cl)|(?<=[A-Za-z0-9\s])(?:10|11)\s?(?=B(?![a-z]))",
               lambda m: " " * len(m.group(0)), text.replace("Ο", "O").replace("О", "O").replace("С", "C"))
    for m in FORMULA.finditer(t):
        f = {"C": int(m.group(1)), "H": int(m.group(2))}
        for e, n in _TOK.findall(m.group(3)):
            f[e] = f.get(e, 0) + (int(n) if n else 1)
        if f["C"] < 3 or f["H"] < 1: continue
        out.append((f, m.start(), m.end()))
    return out


def adducts_near(text, s, e):
    """Adduct labels printed next to a formula, nearest first."""
    lo = max(0, s - 60); w = text[lo:e + 60]
    hits, used = [], []
    for k, rx in _ADD_RX:  # specific patterns first; "M" alone only where nothing longer matched
        for m in rx.finditer(w):
            if any(m.start() < y and x < m.end() for x, y in used): continue
            used.append((m.start(), m.end())); c = lo + m.start()
            hits.append((min(abs(c - e), abs(c + len(m.group(0)) - s)), k))
    return [k for _, k in sorted(hits)][:2]


def _sub(a, b):
    d = {k: a.get(k, 0) - b.get(k, 0) for k in set(a) | set(b)}
    return {k: v for k, v in d.items() if v}


@lru_cache(200000)
def mol_formulas(smiles):
    """(formula dict, charge) for the whole molecule, and for its heaviest fragment if it is a salt/solvate."""
    m = Chem.MolFromSmiles(smiles)
    if m is None: return ()
    out = []
    frags = [m] + (sorted(Chem.GetMolFrags(m, asMols=True), key=lambda x: -x.GetNumHeavyAtoms())[:1] if "." in smiles else [])
    for x in frags:
        f = {}
        for a in Chem.AddHs(x).GetAtoms():
            f[a.GetSymbol()] = f.get(a.GetSymbol(), 0) + 1
        out.append((tuple(sorted(f.items())), Chem.GetFormalCharge(x)))
    return tuple(out)


def mass(f): return sum(MONO[k] * v for k, v in f.items())


MZ = re.compile(r"(?<![\d.])(\d{2,4}\.\d{3,5})(?!\d)")


def evidence(text):
    """Mass evidence in one compound entry: list of formulas with adducts, and candidate m/z values (>= 3 decimals)."""
    text = re.sub(r"[‐-―−]", "-", text)
    text = re.sub(r"M\s?[+•·]\s?\+\s?(?=[A-Z])", "M+", text).replace("⊕", "+")
    fs = [{"f": f, "adducts": adducts_near(text, s, e), "at": s,
           "ea": bool(re.search(r"Anal|require|elemental|Found\s*:?\s*C\b|:?\s*C,?\s?\d\d\.\d", text[max(0, s - 40):e + 40]))} for f, s, e in parse_formula(text)]
    mz = [(float(m.group(1)), m.start()) for m in MZ.finditer(text) if re.search(r"m\s?/\s?z|HR|MS|calc|found|requires|M\s?[+-]", text[max(0, m.start() - 90):m.end() + 40], re.I)]
    return {"formulas": fs, "mz": mz, "negative": bool(re.search(r"\(\s?-\s?\)-?\s?(?:HR|ESI)|negative|ESI\s?-\s?\)|ESI-\)|ESI\(-\)", text))}


def check(smiles, ev, tol=0.0045):
    """'match' / 'mismatch' / 'none' for a structure against `evidence` output. Formula identity uses the printed adduct;
    m/z agreement needs a printed or common adduct and `tol` Da."""
    fr = mol_formulas(smiles)
    if not fr: return "invalid"
    if not ev["formulas"] and not ev["mz"]: return "none"
    neg = ev.get("negative", False)
    for ft, q in fr:
        F = dict(ft)
        for t in ev["formulas"]:
            d = _sub(t["f"], F)
            if q > 0:
                ok = [{}]
            else:
                names = [a for a in t["adducts"]] or (["M-H"] if neg else ["M+H", "M+Na"])
                ok = [{}] + [ADDUCTS[a][0] for a in names]
            if any(d == o for o in ok): return "match"
        if any(k not in MONO for k in F): continue
        m0 = mass(F)
        printed = {a for t in ev["formulas"] for a in t["adducts"]}
        cand = printed or ({"M-H"} if neg else {"M+H", "M+Na"})
        for mz, _ in ev["mz"]:
            if q > 0:
                if abs((m0 - q * ELECTRON) / q - mz) < tol: return "match"
                continue
            for a in cand:
                df, z = ADDUCTS[a]
                x = m0 + sum(MONO[k] * v for k, v in df.items())
                if min(abs((x - z * ELECTRON) / abs(z) - mz), abs(x / abs(z) - mz)) < tol: return "match"
    return "mismatch" if ev["formulas"] or len(ev["mz"]) else "none"


ALPHA = re.compile(r"\[\s*[αa𝛼𝜶]?\s*\]\s*(?:\d|D|[Dd]?\s*[=:+\-]|𝐃|𝟐|[\s\d.,°℃C/]{0,14}[Dλ])|\[α\]|\[𝛼\]|\[𝜶\]|\[\[?α")


def entry_window(before, after, reach_back=2500, reach_fwd=3000):
    """Text of the compound entry around the [α] statement: from the previous [α] statement to the next one.
    `before` ends with the released excerpt; the statement itself sits about 100 characters before its end."""
    t = before + (after or ""); p = len(before) - 101
    ms = [m.start() for m in ALPHA.finditer(t)]
    here = min(ms, key=lambda x: abs(x - p)) if ms else p
    if abs(here - p) > 40: here = p
    prev = max([x for x in ms if x < here - 25], default=max(0, here - reach_back))
    nxt = min([x for x in ms if x > here + 25], default=min(len(t), here + reach_fwd))
    return t, max(prev, here - reach_back), here, min(nxt, here + reach_fwd)
