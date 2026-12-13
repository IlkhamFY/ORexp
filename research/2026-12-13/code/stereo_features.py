"""Public ORexp, repeat 0: check mirrored molecules and cache radius-3 features."""

import os

for _var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[_var] = "1"

import hashlib
import itertools
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import rdkit
from rdkit import Chem, DataStructs
from rdkit.Chem import rdCIPLabeler, rdFingerprintGenerator
from rdkit.Chem import rdMolDescriptors as rd

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
DATA = Path(os.environ.get("OREXP_DATA", "cache/release"))
UNITS = DATA / "data/orexp_benchmark_units.parquet"
CW, CCW = Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW
ATROP = (Chem.BondStereo.STEREOATROPCW, Chem.BondStereo.STEREOATROPCCW)
FP = [
    rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=c)
    for c in (False, True)
]
LOCAL = (
    "count",
    "mr0",
    "mr1",
    "mr2",
    "mr3",
    "gap01",
    "gap12",
    "gap23",
    "contrast",
    "ring",
    "nonC",
    "nbr_aromatic",
    "nbr_pi",
    "nbr_hetero",
    "aromatic_proximity",
    "pi_proximity",
    "contrast_x_aromatic",
    "contrast_x_pi",
)
FEATURES = [f"{agg}_{name}" for agg in ("sum", "dominant") for name in LOCAL]


def units():
    d = pd.read_parquet(UNITS)
    assert d.index.equals(pd.RangeIndex(len(d)))
    assert d.sign.isna().equals(d.withheld)
    for key in ["article", "component", "ik_block1"]:
        assert d.groupby(key).fold_article_r0.nunique().max() == 1
    return d.loc[~d.withheld].copy()


def inverted(m):
    m = Chem.Mol(m)
    for atom in m.GetAtoms():
        if atom.GetChiralTag() in (CW, CCW):
            atom.InvertChirality()
        else:
            assert atom.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
    assert not any(b.GetStereo() in ATROP for b in m.GetBonds())
    return Chem.MolToSmiles(m)


def handedness(tag, values):
    """CW relative to descending MR is positive. A tie has no handedness."""
    if len(set(values)) < 4:
        return 0
    swaps = sum(a < b for a, b in itertools.combinations(values, 2))
    return (1 if tag == CW else -1) * (-1) ** swaps


def local_features(m):
    """Aggregate with identical magnitudes; only the orientation factor changes."""
    h = Chem.AddHs(m)
    atoms = list(h.GetAtoms())
    for atom in atoms:
        atom.ClearProp("_CIPCode")
    rdCIPLabeler.AssignCIPLabels(h, maxRecursiveIterations=2_000_000)
    dist = Chem.GetDistanceMatrix(h)
    mr = np.array([c[1] for c in rd._CalcCrippenContribs(h)])
    aromatic = np.array([a.GetIsAromatic() for a in atoms], float)
    pi = np.array(
        [
            a.GetHybridization()
            in (Chem.HybridizationType.SP, Chem.HybridizationType.SP2)
            for a in atoms
        ],
        float,
    )
    unsigned, orientations = [], []
    for atom in atoms:
        tag = atom.GetChiralTag()
        if tag not in (CW, CCW):
            continue
        # Each atom at 1-3 bonds goes to the ligand(s) on shortest paths to it.
        # Ring ties share that atom's contribution equally, without double counting.
        i = atom.GetIdx()
        nbr = [a.GetIdx() for a in atom.GetNeighbors()]
        shell = (0 < dist[i]) & (dist[i] <= 3)
        through = dist[nbr][:, shell] == dist[i, shell] - 1
        groups = np.round(through @ (mr[shell] / through.sum(axis=0)), 8).tolist()
        if len(groups) == 3:
            groups.append(0.0)  # pyramidal centre: zero-MR virtual fourth ligand
        assert len(groups) == 4
        code = atom.GetProp("_CIPCode") if atom.HasProp("_CIPCode") else ""
        cip = {"R": 1, "S": -1}.get(code, 0)  # no orientation from pseudoasymmetric r/s
        orientations.append([handedness(tag, groups), cip, 1])
        ordered = sorted(groups)
        gaps = [b - a for a, b in itertools.combinations(ordered, 2)]
        contrast = np.prod(gaps) ** (1 / 6)
        weight = np.where(shell, 2.0 ** (-dist[i]), 0.0)
        ar_prox, pi_prox = weight @ aromatic, weight @ pi
        unsigned.append(
            [
                1.0,
                *ordered,
                *np.diff(ordered),
                contrast,
                atom.IsInRing(),
                atom.GetAtomicNum() != 6,
                aromatic[nbr].sum(),
                pi[nbr].sum(),
                sum(atoms[j].GetAtomicNum() not in (1, 6) for j in nbr),
                ar_prox,
                pi_prox,
                ar_prox * contrast,
                pi_prox * contrast,
            ]
        )
    x = np.array(unsigned).reshape(-1, len(LOCAL))
    orient = np.array(orientations).reshape(-1, 3)
    strongest = x[:, LOCAL.index("contrast")]
    chosen = strongest == strongest.max(initial=0)
    weights = chosen / max(1, chosen.sum())
    features = np.hstack((orient.T @ x, (orient.T * weights) @ x))
    return features, np.count_nonzero(orient, axis=0)


def molecule(smi):
    m = Chem.MolFromSmiles(smi)
    mirror = inverted(m)
    reflection = Chem.MolFromSmiles(mirror)
    assert inverted(reflection) == Chem.MolToSmiles(m)
    original, counts = local_features(m)
    reflected, counts_m = local_features(reflection)
    residual = np.max(
        np.abs(original - np.array([[-1], [-1], [1]]) * reflected), axis=1
    )
    assert np.array_equal(counts, counts_m) and residual.max() < 1e-7, (
        smi,
        counts,
        counts_m,
        residual,
    )
    bits = [
        FP[0].GetFingerprint(m),
        FP[1].GetFingerprint(m),
        FP[1].GetFingerprint(reflection),
    ]
    assert bits[0] == FP[0].GetFingerprint(reflection)
    packed = np.stack(
        [np.frombuffer(DataStructs.BitVectToBinaryText(b), np.uint8) for b in bits]
    )
    global_features = [
        m.GetNumHeavyAtoms(),
        rd.CalcNumRotatableBonds(m),
        rd.CalcNumAromaticRings(m),
        rd.CalcNumHeteroatoms(m),
        rd.CalcNumRings(m),
        rd.CalcNumAtomStereoCenters(m),
    ]
    return {
        "x": original,
        "xm": reflected,
        "counts": counts,
        "err": residual,
        "bits": packed,
        "glob": global_features,
        "mirror": mirror,
    }


def descriptors(d):
    """Checkpoint every 500 rows, keyed by release table, software and source."""
    digest = hashlib.sha256(
        Path(__file__).read_bytes() + UNITS.read_bytes() + rdkit.__version__.encode()
    )
    cache = Path("cache/stereo") / digest.hexdigest()[:16]
    cache.mkdir(parents=True, exist_ok=True)
    chunks = []
    for start in range(0, len(d), 500):
        path = cache / f"batch_{start:05}.npz"
        if not path.exists():
            then = time.process_time()
            batch = [molecule(s) for s in d.smiles.iloc[start : start + 500]]
            data = {key: np.stack([row[key] for row in batch]) for key in batch[0]}
            data["cpu"] = np.array([time.process_time() - then])
            tmp = path.with_suffix(".tmp.npz")
            np.savez_compressed(tmp, **data)
            tmp.replace(path)
            print(f"Descriptors: {start + len(batch)}/{len(d)}", flush=True)
        with np.load(path, allow_pickle=False) as f:
            chunks.append(dict(f))
    return {k: np.concatenate([part[k] for part in chunks]) for k in chunks[0]}


if __name__ == "__main__":
    data = descriptors(units())
    print("Max parity residuals (MR, CIP, unsigned):", data["err"].max(axis=0))
    print("CPU seconds:", data["cpu"].sum())
