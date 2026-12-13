"""ORexp geometry sidecar: add UMA-optimised conformer coordinates next to the MMFF mol blocks.
usage: build_uma.py --mode full|pilot --rawdir DIR --outdir DIR
 full : rawdir holds <sid>.pkl from opt_full.py (keys X, ok, steps, E, fmax) and starts_full.pkl sits in rawdir/../starts_full.pkl or --starts
 pilot: rawdir holds pilot pkls (uma_full, uma_ok, steps, energy_eV, fmax_final), used only to test this script
Fallback to the MMFF conformer if: missing, nonfinite, not_converged, collapsed (<0.5 A), cip_inverted vs the MMFF start."""
import os, pickle, argparse, numpy as np, pandas as pd
from multiprocessing import Pool
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')
ap = argparse.ArgumentParser(); ap.add_argument('--mode', required=True); ap.add_argument('--rawdir', required=True); ap.add_argument('--outdir', required=True)
ap.add_argument('--starts', default=None); ap.add_argument('--procs', type=int, default=6)
ap.add_argument('--mmff', default='release/orexp_geom_mmff.parquet')
ap.add_argument('--hf', default='geometry/orexp_geom_mmff.parquet')
A = ap.parse_args()
MODEL = 'uma-s-1p2p1-ft-d4rev'

def load_raw():
    """smiles -> {'sid':..., 'X':[arr|None], 'ok':[], 'steps':[], 'E':[]}"""
    out = {}
    if A.mode == 'full':
        sp = A.starts or os.path.join(os.path.dirname(A.rawdir.rstrip('/')), 'starts_full.pkl')
        S = pickle.load(open(sp, 'rb'))
        for s in S:
            f = os.path.join(A.rawdir, '%d.pkl' % s['sid'])
            r = pickle.load(open(f, 'rb')) if os.path.exists(f) else None
            out[s['smiles']] = {'sid': s['sid'], 'n': len(s['X']), 'r': r}
            if r is not None:
                assert r['smiles'] == s['smiles'] and len(r['X']) == len(s['X'])
    else:
        for f in sorted(os.listdir(A.rawdir)):
            if not f.endswith('.pkl'): continue
            p = pickle.load(open(os.path.join(A.rawdir, f), 'rb'))
            r = {'X': p['uma_full'], 'ok': p['uma_ok'], 'steps': p['steps'], 'E': p['energy_eV']}
            out[p['smiles']] = {'sid': int(f[:-4]), 'n': len(p['uma_full']), 'r': r}
    return out

def coords(mb):
    m = Chem.MolFromMolBlock(mb, removeHs=False, sanitize=False)
    return m, m.GetConformer().GetPositions()

def cip3d(mh, X):
    m = Chem.Mol(mh); m.RemoveAllConformers(); c = Chem.Conformer(m.GetNumAtoms())
    for k, x in enumerate(X): c.SetAtomPosition(k, [float(v) for v in x])
    m.AddConformer(c, assignId=True); Chem.AssignStereochemistryFrom3D(m); return dict(Chem.FindMolChiralCenters(m, includeUnassigned=True)), m

def mb_from(mb, X):
    """Copy of the MMFF mol block text with only the x y z fields of the atom block replaced (same atom order, bond table, header)."""
    L = mb.split('\n'); na = int(L[3][0:3])
    assert len(X) == na
    for k in range(na):
        ln = L[4 + k]; L[4 + k] = '%10.4f%10.4f%10.4f' % (X[k][0], X[k][1], X[k][2]) + ln[30:]
    return '\n'.join(L)

def rt_ok(mh, X, ref):
    try:
        m = Chem.Mol(mh); m.RemoveAllConformers(); c = Chem.Conformer(m.GetNumAtoms())
        for k, x in enumerate(X): c.SetAtomPosition(k, [float(v) for v in x])
        m.AddConformer(c, assignId=True); m2 = Chem.RemoveHs(m); Chem.AssignStereochemistryFrom3D(m2); return bool(Chem.MolToSmiles(m2) == ref)
    except Exception: return False

def work(job):
    smi, rows, n_raw, r = job   # rows: list of (row_index, conformer_id, molblock)
    m0 = Chem.MolFromSmiles(smi); mh = Chem.AddHs(m0); ref = Chem.MolToSmiles(m0); nat = mh.GetNumAtoms()
    res = []
    for ridx, cid, mb in rows:
        d = {'i': ridx, 'src': 'not_computed', 'reason': None, 'mb': None, 'E': None, 'steps': None, 'rt': None, 'chk': {}}
        if cid >= n_raw:                       # conformer not part of the UMA run
            d['reason'] = 'not_in_uma_run'; res.append(d); continue
        mm, X0 = coords(mb)
        if mm.GetNumAtoms() != nat or [a.GetSymbol() for a in mm.GetAtoms()] != [a.GetSymbol() for a in mh.GetAtoms()]:
            d['reason'] = 'atom_order_mismatch'; d['src'] = 'ERROR'; res.append(d); continue
        c0, _ = cip3d(mh, X0)
        X = None; why = None
        if r is None: why = 'missing'
        else:
            X = r['X'][cid]
            if X is None or not np.all(np.isfinite(X)): why = 'nonfinite'
            elif X.shape != (nat, 3): why = 'shape_mismatch'
        if why is None:
            X = np.asarray(X, dtype=np.float64)
            D = np.linalg.norm(X[:, None] - X[None], axis=-1); np.fill_diagonal(D, 9.0); mind = float(D.min())
            c1, _ = cip3d(mh, X)
            inv = any(c0.get(a) in ('R', 'S') and c1.get(a) in ('R', 'S') and c0[a] != c1[a] for a in c0)
            if not r['ok'][cid]: why = 'not_converged'
            elif mind < 0.5: why = 'collapsed'
            elif inv: why = 'cip_inverted'
            d['chk'] = {'min_dist': mind, 'cip_inverted': inv, 'c0': c0, 'c1': c1}
            d['E'] = float(r['E'][cid]); d['steps'] = int(r['steps'][cid])
        if why is None:
            d['src'] = 'uma'; d['mb'] = mb_from(mb, X); d['rt'] = rt_ok(mh, X, ref)
        else:
            d['src'] = 'mmff_fallback'; d['reason'] = why; d['mb'] = mb; d['rt'] = rt_ok(mh, X0, ref)
            d['E'] = None; d['steps'] = None
        res.append(d)
    return res

if __name__ == '__main__':
    os.makedirs(A.outdir, exist_ok=True)
    raw = load_raw(); base = pd.read_parquet(A.mmff); print('base rows', len(base), 'raw structures', len(raw), flush=True)
    jobs = []; sel = base[base.smiles.isin(raw.keys())]
    for smi, g in sel.groupby('smiles', sort=False):
        jobs.append((smi, [(int(i), int(c), mb) for i, c, mb in zip(g.index, g.conformer_id, g.molblock)], raw[smi]['n'], raw[smi]['r']))
    print('jobs', len(jobs), flush=True)
    with Pool(A.procs) as pool: out = [d for rs in pool.imap(work, jobs, chunksize=20) for d in rs]
    base['molblock_uma'] = None; base['uma_geom_source'] = 'not_computed'; base['uma_fallback_reason'] = None
    base['uma_energy_eV'] = np.nan; base['uma_steps'] = pd.array([None] * len(base), dtype='Int32'); base['uma_cip_roundtrip_ok'] = pd.array([None] * len(base), dtype='boolean')
    errs = [d for d in out if d['src'] == 'ERROR']
    for d in out:
        i = d['i']
        if d['src'] == 'ERROR': continue
        base.at[i, 'uma_geom_source'] = d['src']; base.at[i, 'uma_fallback_reason'] = d['reason']
        if d['mb'] is not None: base.at[i, 'molblock_uma'] = d['mb']
        if d['E'] is not None: base.at[i, 'uma_energy_eV'] = d['E']
        if d['steps'] is not None: base.at[i, 'uma_steps'] = d['steps']
        if d['rt'] is not None: base.at[i, 'uma_cip_roundtrip_ok'] = d['rt']
    # not in UMA run: leave reason empty (not_computed is the status)
    base.loc[base.uma_geom_source == 'not_computed', 'uma_fallback_reason'] = None
    base['uma_model'] = np.where(base.uma_geom_source == 'not_computed', None, MODEL)
    cols = list(base.columns); print('errors', len(errs))
    base.to_parquet(os.path.join(A.outdir, 'orexp_geom_mmff_uma_internal.parquet'), compression='zstd', compression_level=9, index=False)
    hf = pd.read_parquet(A.hf, columns=['inchikey'])
    pub = base[base.inchikey.isin(set(hf.inchikey))].reset_index(drop=True)
    pub.to_parquet(os.path.join(A.outdir, 'orexp_geom_mmff.parquet'), compression='zstd', compression_level=9, index=False)
    print('internal', len(base), 'public', len(pub)); print(base.uma_geom_source.value_counts().to_dict()); print(base.uma_fallback_reason.value_counts(dropna=False).to_dict())
