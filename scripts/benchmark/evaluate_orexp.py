"""ORexp benchmark evaluator.

  python evaluate_orexp.py --write-splits orexp_splits.parquet    # export units, labels and all split assignments
  python evaluate_orexp.py predictions.csv [--out metrics.json]   # score a predictions file

Predictions file (CSV or parquet), one row per test unit and split instance:
  inchikey, solvent   unit key (as in the modelling set)
  split               random | scaffold | enantiomer | article | time
  fold                seed (random/scaffold/enantiomer, 0-4), article fold (0-4) or 0 (time)
  score               higher = more likely (+); probability or signed value
  score_mirror        optional: score for the mirror image of the same unit (mirror-image test)
  logabs_pred         optional: predicted log10(1 + |[a]D|)
Units without a value (withheld, not yet rebuilt) are skipped and counted as n_skipped_withheld.
Scores are thresholded at 0.5 if all lie in [0, 1], else at 0 (override with --threshold).
Reported per split (mean and SD over folds): sign AUROC and balanced accuracy, log|a| MAE, enantiomer-pair AUROC
(units whose mirror image is measured in the same solvent), diastereomer-pair sign concordance (same constitution and
solvent, not mirror images, opposite measured signs: fraction ranked correctly), mirror flip fraction (chiral units)."""
import sys, json, argparse
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, balanced_accuracy_score, mean_absolute_error
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from common import load, split_mask, train_mask, mirror_smiles, SEEDS

SPLIT_INSTANCES = [(s, k) for s in ("random", "scaffold", "enantiomer") for k in SEEDS] + [("article", k) for k in range(5)] + [("time", 0)]

def unit_table():
    d = load()
    mir = d.smiles.map(mirror_smiles)
    key = d.smiles + "|" + d.solvent; pos = {k: i for i, k in enumerate(key)}
    t = d[["inchikey", "solvent", "smiles", "sign", "logabs", "ik_block1", "article", "year"]].copy()
    t["chiral"] = (mir != d.smiles).values
    t["mirror_idx"] = [pos.get(m + "|" + s, -1) if c else -1 for m, s, c in zip(mir, d.solvent, t.chiral)]
    for s, k in SPLIT_INSTANCES:
        role = np.where(split_mask(d, s, k), "test", np.where(train_mask(d, s, k), "train", "drop"))
        t[f"{s}_{k}"] = role
    return t

def diastereomer_pairs(t):
    """index pairs (i, j), i < j: same InChIKey first block and solvent, different structure, not mirror images"""
    out = []
    for _, g in t.groupby(["ik_block1", "solvent"]):
        if len(g) < 2: continue
        ix = g.index.values
        for a in range(len(ix)):
            for b in range(a + 1, len(ix)):
                i, j = ix[a], ix[b]
                if t.mirror_idx[i] != j: out.append((i, j))
    return np.array(out, int).reshape(-1, 2)

def concordance(p, y, pairs):
    """pairs with opposite measured signs: fraction where the (+) member gets the higher score (ties count 0.5)"""
    pp = pairs[(y[pairs[:, 0]] != y[pairs[:, 1]]) & (y[pairs[:, 0]] >= 0) & (y[pairs[:, 1]] >= 0)]
    if len(pp) == 0: return None, 0
    pos = np.where(y[pp[:, 0]] == 1, pp[:, 0], pp[:, 1]); neg = np.where(y[pp[:, 0]] == 1, pp[:, 1], pp[:, 0])
    return float(np.mean((p[pos] > p[neg]) + 0.5 * (p[pos] == p[neg]))), len(pp)

def score_instance(t, sub, thr, dpairs):
    keep = ~np.isnan(t.sign.values[sub["idx"].values]); sub = sub[keep]
    i = sub["idx"].values; p = np.full(len(t), np.nan); p[i] = sub.score.values
    y = np.nan_to_num(t.sign.values, nan=-1).astype(int); r = {"n_test": len(i), "n_skipped_withheld": int((~keep).sum())}
    r["sign_auroc"] = float(roc_auc_score(y[i], p[i])); r["sign_bacc"] = float(balanced_accuracy_score(y[i], p[i] > thr))
    if "logabs_pred" in sub: r["logabs_mae"] = float(mean_absolute_error(t.logabs.values[i], sub.logabs_pred.values))
    pr = i[(t.mirror_idx.values[i] >= 0) & (y[np.maximum(t.mirror_idx.values[i], 0)] >= 0)]  # mirror image measured in the same solvent (in the grouped splits it is always in the same test fold)
    r["n_enantiomer_pair_units"] = len(pr)
    r["pair_auroc"] = float(roc_auc_score(y[pr], p[pr])) if len(pr) > 10 and len(set(y[pr])) == 2 else None
    dp = dpairs[~np.isnan(p[dpairs[:, 0]]) & ~np.isnan(p[dpairs[:, 1]])]
    r["diastereomer_concordance"], r["n_diastereomer_pairs_opposite"] = concordance(p, y, dp)
    r["n_diastereomer_pairs"] = len(dp)
    if "score_mirror" in sub:
        c = t.chiral.values[i]
        r["mirror_flip_frac"] = float(np.mean((sub.score.values[c] > thr) != (sub.score_mirror.values[c] > thr)))
    return r

def evaluate(pred, threshold=None, t=None):
    t = unit_table() if t is None else t
    k2i = {k: n for n, k in enumerate(t.inchikey + "|" + t.solvent)}
    pred = pred.copy(); pred["idx"] = (pred.inchikey + "|" + pred.solvent).map(k2i)
    if pred.idx.isna().any(): raise ValueError(f"{int(pred.idx.isna().sum())} rows do not match a unit")
    pred["idx"] = pred.idx.astype(int)
    thr = threshold if threshold is not None else (0.5 if pred.score.between(0, 1).all() else 0.0)
    dpairs = diastereomer_pairs(t); res = {}
    for (s, k), sub in pred.groupby(["split", "fold"]):
        col = f"{s}_{k}"
        if col in t and not (t[col].values[sub.idx.values] == "test").all():
            raise ValueError(f"{s} fold {k}: predictions include units that are not test units of this fold")
        res.setdefault(s, {})[int(k)] = score_instance(t, sub, thr, dpairs)
    summ = {}
    for s, folds in res.items():
        summ[s] = {"n_folds": len(folds)}
        for m in next(iter(folds.values())):
            v = [f[m] for f in folds.values() if f[m] is not None]
            if v: summ[s][m] = {"mean": float(np.mean(v)), "sd": float(np.std(v, ddof=1)) if len(v) > 1 else 0.0}
    return {"threshold": thr, "per_fold": res, "summary": summ}

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("predictions", nargs="?"); ap.add_argument("--out"); ap.add_argument("--threshold", type=float)
    ap.add_argument("--write-splits")
    a = ap.parse_args()
    if a.write_splits:
        t = unit_table(); t.drop(columns=["mirror_idx"]).to_parquet(a.write_splits, index=False) if a.write_splits.endswith(".parquet") else t.to_csv(a.write_splits, index=False)
        print(f"wrote {len(t)} units, {len(SPLIT_INSTANCES)} split instances to {a.write_splits}"); sys.exit()
    if not a.predictions: ap.error("predictions file required")
    pr = pd.read_parquet(a.predictions) if a.predictions.endswith(".parquet") else pd.read_csv(a.predictions)
    r = evaluate(pr, a.threshold)
    for s, v in r["summary"].items():
        print(s, " ".join(f"{m}={x['mean']:.3f}±{x['sd']:.3f}" for m, x in v.items() if isinstance(x, dict)))
    if a.out: json.dump(r, open(a.out, "w"), indent=1)
