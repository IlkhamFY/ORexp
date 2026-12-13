"""Finite-ensemble specific rotation; no experimental response input."""

import hashlib
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile
from time import perf_counter

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolAlign

SEED = 20261213
SOLVENTS = {
    "chloroform": "chcl3", "chloroform-d": "chcl3",
    "dichloromethane": "ch2cl2", "water": "water", "deuterium oxide": "water",
    "methanol": "methanol", "methanol-d4": "methanol", "acetone": "acetone",
    "dmso": "dmso", "acetonitrile": "acetonitrile", "thf": "thf",
    "ethyl acetate": "ethylacetate", "dmf": "dmf", "benzene": "benzene",
    "benzene-d6": "benzene", "diethyl ether": "ether", "hexane": "hexane",
    "toluene": "toluene", "1,4-dioxane": "dioxane", "nitromethane": "nitromethane",
}
BIN = Path(os.environ.get("H3_BIN", ".h3-bin")).resolve()
PARAMS = BIN / "xtb4stda-1.0"
FILES = ["xtb-dist/bin/xtb", "x4", "stda", "xtb4stda-1.0/.param_stda1.xtb",
         "xtb4stda-1.0/.param_stda2.xtb"]
MODES = {
    "pilot": dict(embeds=10, starts=3, ev=14, p=3),
    "search": dict(embeds=32, starts=12, ev=14, p=3),
    "response": dict(embeds=10, starts=3, ev=20, p=4),
}
ENV = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           OMP_STACKSIZE="500M", XTB4STDAHOME=str(PARAMS), XTBHOME=str(BIN / "xtb-dist"),
           XTBPATH=str(BIN / "xtb-dist/share/xtb"))


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def invoke(work, exe, *args, timeout=90):
    run = subprocess.run(
        [BIN / exe, *args], cwd=work, env=ENV, text=True, errors="replace",
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=timeout,
    )
    if run.returncode:
        raise ValueError(f"{exe} exit {run.returncode}")
    return run.stdout


def starts(mol, mode):
    p = AllChem.ETKDGv3()
    p.numThreads = 1
    p.randomSeed = SEED
    p.pruneRmsThresh = 0.25
    indices = list(AllChem.EmbedMultipleConfs(mol, mode["embeds"], p))
    if not indices:
        raise ValueError("no ETKDG geometry")
    if AllChem.MMFFHasAllMoleculeParams(mol):
        prescreen = "MMFF94"
        opt = AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=1, maxIters=300)
    elif AllChem.UFFHasAllMoleculeParams(mol):
        prescreen = "UFF"
        opt = AllChem.UFFOptimizeMoleculeConfs(mol, numThreads=1, maxIters=300)
    else:
        prescreen = "none"
        opt = [(0, 0.) for _ in indices]
    heavy = Chem.RemoveHs(mol)
    keep = []
    for i in sorted(indices, key=lambda k: opt[k][1]):
        if opt[i][0] < 0 or not np.isfinite(opt[i][1]):
            continue
        if keep and opt[i][1] > opt[keep[0]][1] + 8:
            break
        if all(rdMolAlign.GetBestAlignmentTransform(heavy, heavy, i, j)[0] >= .45 for j in keep):
            keep.append(i)
        if len(keep) == mode["starts"]:
            break
    return prescreen, len(indices), keep


def geometry(mol, i, solvent, work):
    Chem.MolToXYZFile(mol, str(work / "input.xyz"), confId=i, precision=12)
    args = ["input.xyz", "--gfn", "2", "--opt", "normal", "--norestart"]
    if solvent:
        args += ["--alpb", solvent]
    out = invoke(work, FILES[0], *args)
    if ("GEOMETRY OPTIMIZATION CONVERGED AFTER" not in out
            or "normal termination of xtb" not in out
            or (solvent and "internal GFN2-xTB/ALPB" not in out)):
        raise ValueError("xTB convergence or solvent")
    final = work / "xtbopt.xyz"
    text = final.read_text()
    energy = float(text.splitlines()[1].split()[1])
    xyz = Chem.MolFromXYZBlock(text)
    if (not math.isfinite(energy) or not xyz or
            [a.GetAtomicNum() for a in xyz.GetAtoms()] != [a.GetAtomicNum() for a in mol.GetAtoms()]):
        raise ValueError("xTB energy or atoms")
    result = Chem.Mol(mol)
    result.RemoveAllConformers()
    result.AddConformer(xyz.GetConformer(), assignId=True)
    distances = Chem.Get3DDistanceMatrix(result)
    if not np.isfinite(distances).all() or np.min(distances + np.eye(len(distances))) < .5:
        raise ValueError("invalid coordinates")
    table = Chem.GetPeriodicTable()
    radii = np.array([table.GetRcovalent(a.GetAtomicNum()) for a in result.GetAtoms()])
    for b in result.GetBonds():
        a, c = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if distances[a, c] > 1.35 * (radii[a] + radii[c]):
            raise ValueError("stretched bond")
    Chem.AssignStereochemistryFrom3D(result, replaceExistingTags=True)
    for before, after in zip(mol.GetAtoms(), result.GetAtoms()):
        if (before.GetChiralTag() in (Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CW)
                and before.GetChiralTag() != after.GetChiralTag()):
            raise ValueError("lost or inverted stereocentre")
    for before, after in zip(mol.GetBonds(), result.GetBonds()):
        if (before.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)
                and before.GetStereo() != after.GetStereo()):
            raise ValueError("lost or inverted double bond")
    return energy, result


def rotation(mol, mode, work):
    # Use the fourth column, specific rotation without the generic n=1.4 factor.
    Chem.MolToXYZFile(mol, str(work / "conformer.xyz"), precision=12)
    out = invoke(work, "x4", "conformer.xyz")
    if "writing mo output" not in out or not (work / "wfn.xtb").is_file():
        raise ValueError("xtb4stda wavefunction")
    (work / "wavelength").write_text("589.3\n")
    out = invoke(work, "stda", "-xtb", "-e", str(mode["ev"]), "-p", str(mode["p"]),
                 "-oprot", "1", timeout=600)
    if not all(k in out for k in ("VELOCITY REPRESENTATION", "alpha(n=1.0)", "RKS-sTD-DFT", "Opt. Rot.")):
        raise ValueError("stda response incomplete")
    table = out.split("alpha(n=1.0)", 1)[1].splitlines()[1].split()
    nm, ev, _, alpha, _, phi = map(float, table)
    if nm != 589.3 or ev != 2.10 or not np.isfinite([alpha, phi]).all():
        raise ValueError("stda wavelength or finite check")
    # Molecular masses in stda and RDKit use slightly different tables.
    if not math.isclose(alpha * Descriptors.MolWt(mol) / 100, phi, rel_tol=.005, abs_tol=.04):
        raise ValueError("stda mass conversion")
    return dict(alpha=alpha, phi=phi, nm=nm, csf=int(re.search(r"(\d+) CSF in total", out)[1]))


def evaluate(row, mode_name="pilot", verify=False):
    mode = MODES[mode_name]
    t0 = perf_counter()
    solvent = SOLVENTS.get(row["solvent"].strip().lower())
    temperature = float(row["T"] or "nan")
    kelvin = temperature + 273.15 if math.isfinite(temperature) else 298.15
    unit = dict(idx=row["idx"], order=row["order"], alpb=solvent or "gas", kelvin=kelvin,
                n_embed=0, n_start=0, n_conf=0, alpha=None, status="pending")
    confs, valid = [], []
    try:
        mol = Chem.AddHs(Chem.MolFromSmiles(row["smiles"]))
        if Chem.GetFormalCharge(mol) or any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
            raise ValueError("unsupported charge or spin")
        unit["prescreen"], unit["n_embed"], picks = starts(mol, mode)
        unit["n_start"] = len(picks)
        for i in picks:
            c = dict(idx=row["idx"], order=row["order"], conf=i, status="pending")
            confs.append(c)
            t1 = perf_counter()
            try:
                with tempfile.TemporaryDirectory() as tmp:
                    c["energy_hartree"], geom = geometry(mol, i, solvent, Path(tmp))
                valid.append((c, geom, Chem.RemoveHs(geom)))
            except (ValueError, RuntimeError, subprocess.TimeoutExpired) as exc:
                c["status"] = str(exc) if not isinstance(exc, subprocess.TimeoutExpired) else "optimization timeout"
            c["geom_s"] = perf_counter() - t1
        if not valid:
            raise ValueError("no valid minimum")
        weights, rotations, heavy = [], [], []
        valid.sort(key=lambda x: x[0]["energy_hartree"])
        for c, geom, stripped in valid:
            delta = (c["energy_hartree"] - valid[0][0]["energy_hartree"]) * 627.509474
            c["delta_kcal"] = delta
            if delta > 3:
                c["status"] = "outside 3 kcal/mol"
                continue
            if any(rdMolAlign.GetBestAlignmentTransform(stripped, prev)[0] < .45 for prev in heavy):
                c["status"] = "duplicate"
                continue
            heavy.append(stripped)
            t1 = perf_counter()
            try:
                with tempfile.TemporaryDirectory() as tmp:
                    c.update(rotation(geom, mode, Path(tmp)))
                if verify:
                    mirror = Chem.Mol(geom)
                    mirror.GetConformer().SetPositions(geom.GetConformer().GetPositions() * [-1, 1, 1])
                    with tempfile.TemporaryDirectory() as tmp:
                        c["mirror"] = rotation(mirror, mode, Path(tmp))["alpha"]
                    if not math.isclose(-c["alpha"], c["mirror"], rel_tol=1e-3, abs_tol=.05):
                        raise ValueError("reflection test")
                c["status"] = "ok"
                weights.append(math.exp(-delta / (.00198720425864 * kelvin)))
                rotations.append(c["alpha"])
            except (ValueError, RuntimeError, subprocess.TimeoutExpired) as exc:
                c["status"] = str(exc) if not isinstance(exc, subprocess.TimeoutExpired) else "response timeout"
            c["resp_s"] = perf_counter() - t1
        if not rotations or len(rotations) != len(heavy):
            raise ValueError("incomplete response set")
        w = np.array(weights) / sum(weights)
        for c, p in zip((c for c, _, _ in valid if c["status"] == "ok"), w, strict=True):
            c["weight"] = float(p)
        alpha = float(w @ rotations)
        denom = float(w @ np.abs(rotations))
        unit.update(status="ok", n_conf=len(heavy), alpha=alpha, alpha_minimum=rotations[0],
                    flip=int(min(rotations) < 0 < max(rotations)), max_weight=float(w[0]),
                    cancellation=1 - abs(alpha) / denom if denom else None,
                    alpha_abs_mean=denom)
    except (ValueError, RuntimeError) as exc:
        unit["status"] = str(exc)
    unit["wall_s"] = perf_counter() - t0
    return unit, confs
