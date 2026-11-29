"""Shared helpers for the ORexp benchmark: unit table, split assignment, mirror images, fingerprints."""
import os
import numpy as np, pandas as pd
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
RDLogger.DisableLog("rdApp.*")
UNITS = Path(os.environ.get("ORX_UNITS", "data/orexp_benchmark_units.parquet"))  # file from the Hugging Face dataset
SEEDS = [0, 1, 2, 3, 4]
SPLITS = ["random", "scaffold", "enantiomer"]
TEST_FRAC = 0.2

def load(path=None):
    """Benchmark units (one row per structure and solvent) with article and time split columns.
    Units marked `withheld` have no value until scripts/rebuild_withheld.py has filled them."""
    return pd.read_parquet(path or UNITS)

def group_split(groups, seed, frac=TEST_FRAC):
    """Assign whole groups to test in random order until the test fraction is reached."""
    rng = np.random.default_rng(seed)
    g = pd.Series(groups)
    sizes = g.value_counts()
    order = rng.permutation(sizes.index.values)
    target = frac * len(g); test_groups = set(); n = 0
    for k in order:
        if n >= target: break
        if n + sizes[k] > 1.5 * target and sizes[k] > 0.05 * len(g):
            continue  # skip giant groups so the test fraction stays near target
        test_groups.add(k); n += sizes[k]
    return g.isin(test_groups).values

def split_mask(df, kind, seed):
    if kind == "random":
        rng = np.random.default_rng(seed)
        m = np.zeros(len(df), bool); m[rng.permutation(len(df))[: int(round(TEST_FRAC * len(df)))]] = True
        return m
    if kind == "enantiomer":
        return group_split(df.ik_block1.values, seed)
    if kind == "scaffold":
        # Murcko scaffold without stereo; acyclic molecules are grouped by InChIKey connectivity block,
        # so enantiomers and diastereomers always share a group in this split too
        key = np.where(df.scaffold.values == "", "acyc:" + df.ik_block1.values, df.scaffold.values)
        return group_split(key, seed)
    if kind.startswith("article"):
        # article split: test = fold `seed` of repeat r (kind "article" = r0, "article_r3" = r3);
        # seed >= 100 means a validation draw inside a training part: whole article components
        if seed >= 100 or "fold_article_r0" not in df: return group_split(df.component.values, seed)
        r = kind.split("_r")[1] if "_r" in kind else "0"
        return df[f"fold_article_r{r}"].values == seed
    if kind == "time":
        # time split: test = units first published >= 2022; train_mask() excludes 2021 and unknown years
        if seed >= 100 or "fold_article_r0" not in df: return group_split(df.component.values, seed)
        return df.time_role.values == "test"
    raise ValueError(kind)

def train_mask(df, kind, seed):
    te = split_mask(df, kind, seed)
    if kind == "time" and seed < 100: return df.time_role.values == "train"
    return ~te

def mirror_smiles(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None: return None
    for a in m.GetAtoms():
        t = a.GetChiralTag()
        if t == Chem.ChiralType.CHI_TETRAHEDRAL_CW: a.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
        elif t == Chem.ChiralType.CHI_TETRAHEDRAL_CCW: a.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    return Chem.MolToSmiles(m)

_gen = {}
def ecfp(smiles, chiral=True, n=2048, r=2):
    k = (chiral, n, r)
    if k not in _gen:
        _gen[k] = rdFingerprintGenerator.GetMorganGenerator(radius=r, fpSize=n, includeChirality=chiral)
    X = np.zeros((len(smiles), n), np.uint8)
    for i, s in enumerate(smiles):
        X[i] = _gen[k].GetCountFingerprintAsNumPy(Chem.MolFromSmiles(s)).clip(0, 255)
    return X

TOP_SOLV = ["chloroform", "methanol", "dichloromethane", "ethanol", "acetone", "water", "THF", "DMSO", "ethyl acetate", "acetonitrile"]
def cond_feats(df):
    S = np.stack([(df.solvent.values == s) for s in TOP_SOLV], 1).astype(np.float32)
    other = (~S.any(1)).astype(np.float32)[:, None]
    T = df["T"].fillna(23.0).values[:, None].astype(np.float32)
    c = np.log10(df["conc"].clip(lower=1e-3).fillna(0.5)).values[:, None].astype(np.float32)
    return np.hstack([S, other, T, c])
