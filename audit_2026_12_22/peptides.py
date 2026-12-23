"""Peptide and cyclic-peptide shorthand -> SMILES with explicit L/D stereochemistry.

Built residue by residue; anything not in the tables makes the parse fail. Residues without D/L are L by the IUPAC-IUB
convention and are flagged `implied_L`."""
import re
from rdkit import Chem

# side chain on CA for an L residue written N[C@@H](R)C(=O); special residues give the whole unit with {N} handled by the ring
SC = {"Ala": "C", "Val": "C(C)C", "Leu": "CC(C)C", "Ile": "[C@@H](C)CC", "alloIle": "[C@H](C)CC", "Phe": "Cc1ccccc1", "Tyr": "Cc1ccc(O)cc1", "Trp": "Cc1c[nH]c2ccccc12", "Ser": "CO", "Thr": "[C@@H](C)O", "alloThr": "[C@H](C)O",
      "Cys": "CS", "Met": "CCSC", "Asp": "CC(=O)O", "Asn": "CC(N)=O", "Glu": "CCC(=O)O", "Gln": "CCC(N)=O", "Lys": "CCCCN", "Arg": "CCCNC(=N)N", "His": "Cc1c[nH]cn1", "Orn": "CCCN", "Dab": "CCN", "Dap": "CN", "Nle": "CCCC", "Nva": "CCC",
      "Abu": "CC", "Phg": "c1ccccc1", "Hph": "CCc1ccccc1", "Cha": "CC1CCCCC1", "Tle": "C(C)(C)C", "Chg": "C1CCCCC1", "Pra": "CC#C", "Hse": "CCO", "Hle": "CCC(C)C", "Allylgly": "CC=C"}
RING = {"Pro": ("N1CCC[C@H]1C(=O)", "N1CCC[C@@H]1C(=O)"), "Pip": ("N1CCCC[C@H]1C(=O)", "N1CCCC[C@@H]1C(=O)"), "Aze": ("N1CC[C@H]1C(=O)", "N1CC[C@@H]1C(=O)"),
        "Hyp": ("N1C[C@H](O)C[C@H]1C(=O)", "N1C[C@@H](O)C[C@@H]1C(=O)"), "cHyp": ("N1C[C@@H](O)C[C@H]1C(=O)", "N1C[C@H](O)C[C@@H]1C(=O)")}
ACHIRAL = {"Gly": "NCC(=O)", "Sar": "N(C)CC(=O)", "Aib": "NC(C)(C)C(=O)", "βAla": "NCCC(=O)", "bAla": "NCCC(=O)", "Gaba": "NCCCC(=O)", "GABA": "NCCCC(=O)"}
SIDE = {  # side-chain protection: residue -> {group: side chain}
    "Ser": {"tBu": "COC(C)(C)C", "Bn": "COCc1ccccc1", "Bzl": "COCc1ccccc1", "TBS": "CO[Si](C)(C)C(C)(C)C", "TBDMS": "CO[Si](C)(C)C(C)(C)C", "Ac": "COC(C)=O", "TBDPS": "CO[Si](c3ccccc3)(c3ccccc3)C(C)(C)C", "Trt": "COC(c3ccccc3)(c3ccccc3)c3ccccc3"},
    "Thr": {"tBu": "[C@@H](C)OC(C)(C)C", "Bn": "[C@@H](C)OCc1ccccc1", "Bzl": "[C@@H](C)OCc1ccccc1", "TBS": "[C@@H](C)O[Si](C)(C)C(C)(C)C"},
    "Tyr": {"tBu": "Cc1ccc(OC(C)(C)C)cc1", "Bn": "Cc1ccc(OCc3ccccc3)cc1", "Bzl": "Cc1ccc(OCc3ccccc3)cc1", "Me": "Cc1ccc(OC)cc1", "OMe": "Cc1ccc(OC)cc1", "TBS": "Cc1ccc(O[Si](C)(C)C(C)(C)C)cc1", "All": "Cc1ccc(OCC=C)cc1"},
    "Lys": {"Boc": "CCCCNC(=O)OC(C)(C)C", "Cbz": "CCCCNC(=O)OCc3ccccc3", "Z": "CCCCNC(=O)OCc3ccccc3", "Fmoc": "CCCCNC(=O)OCC3c4ccccc4-c4ccccc43", "Ac": "CCCCNC(C)=O", "Alloc": "CCCCNC(=O)OCC=C"},
    "Orn": {"Boc": "CCCNC(=O)OC(C)(C)C", "Cbz": "CCCNC(=O)OCc3ccccc3", "Z": "CCCNC(=O)OCc3ccccc3"}, "Dap": {"Boc": "CNC(=O)OC(C)(C)C", "Cbz": "CNC(=O)OCc3ccccc3"}, "Dab": {"Boc": "CCNC(=O)OC(C)(C)C"},
    "Asp": {k: "CC(=O)O" + v for k, v in {"tBu": "C(C)(C)C", "OtBu": "C(C)(C)C", "OMe": "C", "OBn": "Cc3ccccc3", "OBzl": "Cc3ccccc3", "Bn": "Cc3ccccc3", "OAll": "CC=C"}.items()},
    "Glu": {k: "CCC(=O)O" + v for k, v in {"tBu": "C(C)(C)C", "OtBu": "C(C)(C)C", "OMe": "C", "OBn": "Cc3ccccc3", "OBzl": "Cc3ccccc3", "Bn": "Cc3ccccc3", "OAll": "CC=C"}.items()},
    "Trp": {"Boc": "Cc1cn(C(=O)OC(C)(C)C)c2ccccc12", "Me": "Cc1cn(C)c2ccccc12"}, "Cys": {"Trt": "CSC(c3ccccc3)(c3ccccc3)c3ccccc3", "Bn": "CSCc3ccccc3", "Bzl": "CSCc3ccccc3", "Me": "CSC", "tBu": "CSC(C)(C)C", "Acm": "CSCNC(C)=O"},
    "Asn": {"Trt": "CC(=O)NC(c3ccccc3)(c3ccccc3)c3ccccc3"}, "Gln": {"Trt": "CCC(=O)NC(c3ccccc3)(c3ccccc3)c3ccccc3"}, "His": {"Trt": "Cc1cn(C(c3ccccc3)(c3ccccc3)c3ccccc3)cn1"},
}
NCAP = {"H": "", "Boc": "CC(C)(C)OC(=O)", "Cbz": "O=C(OCc9ccccc9)", "Z": "O=C(OCc9ccccc9)", "Fmoc": "O=C(OCC9c8ccccc8-c8ccccc89)", "Ac": "CC(=O)", "Bz": "O=C(c9ccccc9)", "TFA": "O=C(C(F)(F)F)", "Tfa": "O=C(C(F)(F)F)", "Ts": "Cc9ccc(cc9)S(=O)(=O)", "Tos": "Cc9ccc(cc9)S(=O)(=O)",
        "Alloc": "C=CCOC(=O)", "Piv": "CC(C)(C)C(=O)", "For": "O=C", "Troc": "O=C(OCC(Cl)(Cl)Cl)", "Teoc": "O=C(OCC[Si](C)(C)C)", "Moc": "COC(=O)", "Me": "C", "Bn": "c9ccccc9C"}
CCAP = {"OH": "O", "NH2": "N", "OMe": "OC", "OEt": "OCC", "OBn": "OCc9ccccc9", "OBzl": "OCc9ccccc9", "OtBu": "OC(C)(C)C", "OBut": "OC(C)(C)C", "OAll": "OCC=C", "OAllyl": "OCC=C", "NHMe": "NC", "NMe2": "N(C)C", "OiPr": "OC(C)C", "NHBn": "NCc9ccccc9", "NHtBu": "NC(C)(C)C", "NHiPr": "NC(C)C",
        "NHPh": "Nc9ccccc9", "OPh": "Oc9ccccc9", "NHEt": "NCC", "OSu": "ON9C(=O)CCC9=O", "OPfp": "Oc9c(F)c(F)c(F)c(F)c9F", "H": "[H]", "OTMSE": "OCC[Si](C)(C)C", "N(OMe)Me": "N(C)OC"}
FULL = {"alanyl": "Ala", "alanine": "Ala", "valyl": "Val", "valine": "Val", "leucyl": "Leu", "leucine": "Leu", "isoleucyl": "Ile", "isoleucine": "Ile", "phenylalanyl": "Phe", "phenylalanine": "Phe", "tyrosyl": "Tyr", "tyrosine": "Tyr", "tryptophyl": "Trp", "tryptophanyl": "Trp", "tryptophan": "Trp", "seryl": "Ser",
        "serine": "Ser", "threonyl": "Thr", "threonine": "Thr", "prolyl": "Pro", "proline": "Pro", "methionyl": "Met", "methionine": "Met", "glycyl": "Gly", "glycine": "Gly", "histidyl": "His", "histidine": "His", "lysyl": "Lys", "lysine": "Lys"}
RES = "|".join(sorted(set(SC) | set(RING) | set(ACHIRAL), key=len, reverse=True))
TOK = re.compile(r"^(?:\(?(?P<cfg>[DL])\)?-?)?(?P<nme>N-?\(?Me\)?-?|Me|MeN-?)?(?:\(?(?P<cfg2>[DL])\)?-)?(?P<mod>trans-(?:4-)?|cis-(?:4-)?|allo-?|4-?(?:OH|hydroxy)-?|\(4[RS]\)-?)?(?P<res>" + RES + r")(?:\((?P<sp>[A-Za-z]{1,6})\))?$")
AL = {"C": "@@", "D": "@"}


def _norm(s):
    s = re.sub(r"[‐‑‒–—―−]", "-", s).replace("’", "'").replace("′", "'")
    s = re.sub(r"\s*([-(),])\s*", r"\1", s.strip(" .,;:"))
    s = re.sub(r"(?<![A-Za-z])([dl])(?=-)", lambda m: m.group(1).upper(), s)
    s = re.sub(r"(?<![A-Za-z])([dl])-(?=trans|cis|allo|[A-Z])", lambda m: m.group(1).upper() + "-", s)
    s = re.sub(r"O-?t-?-?B[uU]\b|O-?tert-?Bu|OBu\^?t", "OtBu", s); s = re.sub(r"\bt-?Bu\b|tert-?Bu\b", "tBu", s)
    s = re.sub(r"β-?Ala|\bbeta-Ala", "βAla", s); s = re.sub(r"(?i)hydroxyproline|hydroxyprolyl", "Hyp", s)
    s = re.sub(r"\b(" + "|".join(sorted(FULL, key=len, reverse=True)) + r")\b", lambda m: FULL[m.group(1).lower()], s, flags=re.I)
    s = re.sub(r"CO2(Me|Et|Bn|tBu)$", r"O\1", s); s = re.sub(r"COOMe$", "OMe", s)
    return s


def _residue(tok):
    m = TOK.match(tok)
    if not m: return None
    cfg = m["cfg"] or m["cfg2"]; r = m["res"]; mod = (m["mod"] or "").strip("-"); nme = bool(m["nme"]); sp = m["sp"]; implied = cfg is None; cfg = cfg or "L"
    if r in ACHIRAL:
        if mod or sp: return None
        u = ACHIRAL[r]
        if nme: u = u.replace("N", "N(C)", 1) if "N(C)" not in u else None
        return (u, False) if u else None
    if r in RING:
        if nme or sp: return None
        if r == "Pro" and mod.startswith(("trans", "4-OH", "4OH", "4-hydroxy")): return None  # needs an explicit hydroxy residue name
        if r == "Hyp" and mod.startswith("cis"): r = "cHyp"
        elif r != "Hyp" and mod: return None
        return RING[r][0 if cfg == "L" else 1], implied
    if mod.startswith("allo"):
        if r not in ("Ile", "Thr"): return None
        r = "allo" + r
    elif mod: return None
    sc = SC[r]
    if sp:
        sc = SIDE.get(r, {}).get(sp)
        if sc is None: return None
    if cfg == "D": sc = re.sub(r"^\[C(@@?)H\]", lambda m: "[C" + ("@" if m.group(1) == "@@" else "@@") + "H]", sc)
    return f"N{'(C)' if nme else ''}[C{'@@' if cfg == 'L' else '@'}H]({sc})C(=O)", implied


def _split(s):
    """Split on hyphens outside brackets, then re-attach D/L/N-Me/trans prefixes to their residue."""
    out, d, cur = [], 0, ""
    for ch in s:
        d += ch == "("; d -= ch == ")"
        if ch == "-" and d == 0: out.append(cur); cur = ""
        else: cur += ch
    out.append(cur); res, pre = [], ""
    for t in out:
        if t in ("D", "L", "(D)", "(L)", "N", "NMe", "N(Me)", "trans", "cis", "allo", "4", "Me") and t != out[-1]: pre += t + "-"
        elif pre and t == "": return None
        else: res.append(pre + t); pre = ""
    return None if pre else res


def parse(name):
    """(SMILES, kind, implied_L) or None."""
    s = _norm(name)
    m = re.match(r"^(?:[Cc]yclo|c)\s*[-]?[\(\[](.+)[\)\]](?:\(?\d?\)?)?$", s)
    if m:
        tk = _split(m.group(1).strip("-"))
        if not tk or not 2 <= len(tk) <= 12: return None
        rs = [_residue(t) for t in tk]
        if any(r is None for r in rs): return None
        u = [r[0] for r in rs]
        # ring closure %10 between the first nitrogen and the last carbonyl carbon
        first = re.sub(r"^N(1?)", lambda k: "N%10" + k.group(1), u[0], count=1)
        body = first + "".join(u[1:]); smi = re.sub(r"C\(=O\)$", "C%10=O", body)
        kind = "cyclic"; imp = any(r[1] for r in rs)
    else:
        tk = _split(s)
        if not tk or not 2 <= len(tk) <= 16: return None
        n = c = None
        if tk[0] in NCAP: n = tk.pop(0)
        if tk and tk[-1] in CCAP: c = tk.pop()
        if (n is None and c is None) or not tk: return None
        rs = [_residue(t) for t in tk]
        if any(r is None for r in rs): return None
        if len(tk) == 1 and n in (None, "H") and c in (None, "OH") and "(" not in tk[0]: return None
        smi = (NCAP[n] if n else "") + "".join(r[0] for r in rs) + (CCAP[c] if c else "O"); kind = "linear"; imp = any(r[1] for r in rs)
    mol = Chem.MolFromSmiles(smi)
    return (Chem.MolToSmiles(mol), kind, imp) if mol else None


if __name__ == "__main__":
    from rdkit import RDLogger; RDLogger.DisableLog("rdApp.*")
    for t in ["Cyclo(L-Pro-L-Phe)", "cyclo(D-Pro-L-Leu)", "Cyclo(L-trans-Hyp-L-Phe)", "Boc-L-Phe-L-Ala-OMe", "Fmoc-L-Ala-L-Val-L-Leu-Ot-Bu", "Boc-Ile-Thr(Bn)-OMe", "cyclo (l-Pro-l-Tyr)", "Cbz-D-allo-Ile-OMe", "H-Lys(Boc)-OH"]: print(t, parse(t))
