"""Axial chirality. OPSIN >= 2.10 parses Ra/Sa, M/P and the bare R/S of a biaryl, but plain SMILES (and standard InChI) drop the
axis. The descriptor survives only in extended SMILES, so every name is re-run with `-o extendedsmi` and the axis is kept as CXSMILES."""
import re, subprocess
from rdkit import Chem

ATROP = (Chem.BondStereo.STEREOATROPCW, Chem.BondStereo.STEREOATROPCCW)


def extended(names, jar, threads=3):
    p = subprocess.run(["java", "-Xmx3g", "-jar", jar, "-oextendedsmi", "-t", str(threads)], input="\n".join(re.sub(r"[\r\n]", " ", n) for n in names) + "\n", capture_output=True, text=True)
    o = [l for l in p.stdout.split("\n") if not l.startswith("WARNING: sun.reflect")]
    return [x or None for x in (o[:-1] if o and o[-1] == "" else o)]


def flagged(ext):
    """OPSIN wrote an axis into the extended SMILES, whether or not RDKit can hold it (it cannot for biaryls bridged by a ring)."""
    return bool(ext and re.search(r"[|,]w[UD]:", ext))


def axis(ext):
    """(canonical CXSMILES with the axis, number of assigned axes) or None."""
    if not ext: return None
    m = re.match(r"^(\S+)(?:\s+\|(.*)\|)?$", ext)
    w = re.findall(r"w[UD]:\d+\.\d+(?:,\d+\.\d+)*", m.group(2) or "") if m else []
    if not w: return None
    x = Chem.MolFromSmiles(f"{m.group(1)} |{','.join(w)}|")
    if x is None: return None
    n = sum(b.GetStereo() in ATROP for b in x.GetBonds())
    if not n: return None
    p = Chem.SmilesWriteParams()
    return Chem.MolToCXSmiles(x, p, Chem.CXSmilesFields.CX_BOND_ATROPISOMER), n


def roundtrip(name, cx):
    """True if RDKit's CIP labeler reads the printed axial descriptor back from the CXSMILES (Ra = M, Sa = P). None if the name
    carries no descriptor that can be assigned to the single axis with certainty."""
    from rdkit.Chem import rdCIPLabeler
    m = Chem.MolFromSmiles(cx); rdCIPLabeler.AssignCIPLabels(m)
    lab = [b.GetProp("_CIPCode") for b in m.GetBonds() if b.HasProp("_CIPCode") and b.GetStereo() in ATROP]
    q = re.search(r"\(\s*(?:R_?a|aR|Rax|M|S_?a|aS|Sax|P)\b", name); central = Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False)
    if q: want = "M" if re.search(r"R|M", q.group(0)) else "P"
    else:
        w = re.findall(r"\((R|S)\)-", name)
        if len(w) != 1 or central or len(lab) > 1: return None
        want = "M" if w[0] == "R" else "P"
    return lab == [want]
