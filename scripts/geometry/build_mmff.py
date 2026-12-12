"""ORexp 3D sidecar: ETKDGv3 + MMFF94 (<=2 conformers), same settings/seed as benchmark/code/gen_conf.py.
Reuses benchmark/chiro/conformers.pkl heavy-atom coords where available (verified against a regeneration that adds H).
Resume-safe: one pickle per chunk in chunks/. Usage: python build_mmff.py [nproc]"""
import os, sys, pickle, time, json
import numpy as np, pandas as pd
from multiprocessing import Pool
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem
RDLogger.DisableLog("rdApp.*")
ROOT = os.environ.get("ORX_ROOT", "."); W = os.environ.get("ORX_WORK", "geom_work"); CH = W + "/chunks"
SEED = 20261125; N_CONF = 2; CHUNK = 250
os.makedirs(CH, exist_ok=True)

def targets():
    d = pd.read_parquet(ROOT + "/release/orexp_release.parquet", columns=["record_id", "inchikey", "smiles", "tier"])
    v = d[d.smiles.notna() & (d.smiles.str.strip() != "")]
    S = v.drop_duplicates("inchikey")[["inchikey", "smiles"]].sort_values("inchikey").reset_index(drop=True)
    C = pickle.load(open(ROOT + "/benchmark/chiro/conformers.pkl", "rb"))
    bench = {}
    for s, c, h in zip(C["smiles"], C["conf"], C["how"]):
        bench.setdefault(s, (c, h))
    return S, bench

def embed(smi):
    m0 = Chem.MolFromSmiles(smi); m = Chem.AddHs(m0)
    p = AllChem.ETKDGv3(); p.randomSeed = SEED; p.timeout = 60; p.pruneRmsThresh = 0.5
    ids = [i for i in AllChem.EmbedMultipleConfs(m, numConfs=N_CONF, params=p) if i >= 0]; how = "etkdg"
    if not ids:
        p.useRandomCoords = True; ids = [i for i in AllChem.EmbedMultipleConfs(m, numConfs=N_CONF, params=p) if i >= 0]; how = "etkdg_random_coords"
    if not ids: return m0, None, "failed"
    try:
        if AllChem.MMFFHasAllMoleculeParams(m):
            AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=500); how += "+mmff"
    except Exception:
        pass
    return m0, m, how

def cip_ok(m, cid, ref_smi):
    try:
        mh = Chem.Mol(m); mh.RemoveAllConformers(); mh.AddConformer(Chem.Conformer(m.GetConformer(cid)), assignId=True)
        mh2 = Chem.RemoveHs(mh); Chem.AssignStereochemistryFrom3D(mh2)
        return bool(Chem.MolToSmiles(mh2) == ref_smi)
    except Exception:
        return False

def mmff_energy(m, cid):
    try:
        if not AllChem.MMFFHasAllMoleculeParams(m): return None
        mp = AllChem.MMFFGetMoleculeProperties(m, mmffVariant="MMFF94")
        ff = AllChem.MMFFGetMoleculeForceField(m, mp, confId=cid)
        e = float(ff.CalcEnergy()); return e if np.isfinite(e) else None
    except Exception:
        return None

def one(arg):
    ik, smi, b = arg
    out = {"inchikey": ik, "smiles": smi, "confs": [], "status": None, "source": None, "bench_how": None if b is None else b[1],
           "heavy_maxdiff_vs_benchmark": None, "embed_how": None}
    try:
        m0, m, how = embed(smi)
    except Exception as e:
        m0, m, how = Chem.MolFromSmiles(smi), None, "failed_exception"
    out["embed_how"] = how
    ref_smi = Chem.MolToSmiles(m0)
    n = m0.GetNumAtoms()
    ref = None if b is None else b[0]
    if b is not None and ref is not None and m is not None:
        X = [c.GetPositions()[:n] for c in m.GetConformers()]
        if len(X) == len(ref):
            out["heavy_maxdiff_vs_benchmark"] = float(max(np.abs(a - r).max() for a, r in zip(X, ref)))
        else:
            out["heavy_maxdiff_vs_benchmark"] = -1.0  # conformer count differs
    use_bench = b is not None and ref is not None and out["heavy_maxdiff_vs_benchmark"] is not None and 0 <= out["heavy_maxdiff_vs_benchmark"] <= 1e-4
    if use_bench:
        # overwrite heavy-atom coords with the exact stored benchmark values (float32), keep regenerated H
        for k, r in enumerate(ref):
            c = m.GetConformer(k)
            for a in range(n): c.SetAtomPosition(a, [float(x) for x in r[a]])
        out["source"] = "benchmark_conformers.pkl"
    elif m is not None:
        out["source"] = "generated"
    fallback2d = False
    if b is not None and ref is None:
        fallback2d = True  # benchmark embedding failed: flat 2D coords (Compute2DCoords), as in chiro_feat.py
        m = Chem.Mol(m0); AllChem.Compute2DCoords(m); out["source"] = "benchmark_2d_fallback"
    elif m is None:
        fallback2d = True
        m = Chem.Mol(m0); AllChem.Compute2DCoords(m); out["source"] = "generated_2d_fallback"
    elif b is not None and not use_bench:
        # regeneration disagrees with stored benchmark coords: rebuild from stored heavy coords and place H
        mh = Chem.Mol(m0); cf = []
        for r in ref:
            c = Chem.Conformer(n)
            for a in range(n): c.SetAtomPosition(a, [float(x) for x in r[a]])
            cf.append(c)
        for c in cf: mh.AddConformer(c, assignId=True)
        m = Chem.AddHs(mh, addCoords=True); out["source"] = "benchmark_conformers.pkl_reH"
    mmff_done = ("+mmff" in how) and not fallback2d
    for k, c in enumerate(m.GetConformers()):
        out["confs"].append({"conformer_id": k, "molblock": Chem.MolToMolBlock(m, confId=c.GetId()),
                             "mmff_energy_kcal": mmff_energy(m, c.GetId()) if mmff_done else None,
                             "cip_roundtrip_ok": cip_ok(m, c.GetId(), ref_smi), "embed_fallback_2d": fallback2d,
                             "n_atoms_with_h": m.GetNumAtoms(), "n_heavy": n})
    out["status"] = "ok"
    return out

def run_chunk(ci, items):
    path = f"{CH}/chunk_{ci:04d}.pkl"
    if os.path.exists(path): return ci, "cached"
    res = [one(it) for it in items]
    tmp = path + ".tmp"; pickle.dump(res, open(tmp, "wb")); os.replace(tmp, path)
    return ci, "done"

if __name__ == "__main__":
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    S, bench = targets()
    items = [(ik, s, bench.get(s)) for ik, s in zip(S.inchikey, S.smiles)]
    chunks = [items[i:i + CHUNK] for i in range(0, len(items), CHUNK)]
    print("structures", len(items), "in benchmark", sum(b is not None for _, _, b in items), "chunks", len(chunks), flush=True)
    t0 = time.time()
    with Pool(nproc) as pool:
        for k, (ci, st) in enumerate(pool.starmap(run_chunk, list(enumerate(chunks)))):
            print(k + 1, ci, st, round(time.time() - t0), flush=True)
    print("ALLDONE", round(time.time() - t0), flush=True)
