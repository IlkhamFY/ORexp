"""Public training-volume sensitivity, not a reproduction of workstation training."""

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, vstack, hstack
from lightgbm import LGBMClassifier
from sklearn.linear_model import LogisticRegression
from inputs import CACHE, OUT, SEED, common
from alignment import features
from stereo import knn
from stereo_features import descriptors
from stats_or import Bootstrap, ci

FRACTIONS = [5, 100, 10, 20, 40, 80]


def matrix(d):
    cond = csr_matrix(common.cond_feats(d))

    def m(s):
        return hstack([csr_matrix(common.ecfp(s)), cond], format="csr")

    return m(d.smiles), m(d.smiles.map(common.mirror_smiles))


def main():
    d = pd.read_parquet(CACHE / "cohort.parquet")
    y = d.sign.to_numpy()
    x, xm = matrix(d)
    raw = descriptors(d)
    mr = np.round(0.5 * (raw["x"][:, 0] - raw["xm"][:, 0]), 10)
    del raw
    ext = features(d)
    sets = []
    for k in range(3):
        te = d.fold.values == k
        articles = np.random.default_rng(SEED + k).permutation(
            np.unique(d.article[~te])
        )
        sets.append((te, articles, Bootstrap(d.article[te], seed=SEED + k)))
    result = []
    for pct in FRACTIONS:
        estimates = []
        ns = []
        for k, (te, articles, b) in enumerate(sets):
            n = round(len(articles) * pct / 100)
            tr = d.article.isin(articles[:n]).to_numpy()
            assert not set(d.component[te]).intersection(d.component[tr])
            ns.append(n)
            path = CACHE / f"volume_f{k}_{pct}.npz"
            if not path.exists():
                model = LGBMClassifier(
                    n_estimators=150,
                    learning_rate=0.05,
                    random_state=SEED + k,
                    deterministic=True,
                    force_col_wise=True,
                    verbosity=-1,
                    n_jobs=1,
                )
                model.fit(vstack([x[tr], xm[tr]]), np.r_[y[tr], 1 - y[tr]])
                pred = model.booster_.predict
                mirror = 0.5 + 0.5 * (
                    pred(x[te], num_threads=1) - pred(xm[te], num_threads=1)
                )
                scale = np.sqrt(np.mean(mr[tr] ** 2, axis=0))
                u = mr / np.where(scale > 1e-8, scale, 1.0)
                odd = 0.5 + 0.5 * (knn(u[tr], y[tr], u[te]) - knn(u[tr], y[tr], -u[te]))
                lr = LogisticRegression(
                    C=1,
                    solver="liblinear",
                    fit_intercept=False,
                    max_iter=500,
                    random_state=SEED,
                )
                oriented = lr.fit(ext[tr], y[tr]).predict_proba(ext[te])[:, 1]
                np.savez(path, mirror=mirror, odd=odd, oriented=oriented)
            with np.load(path) as p:
                estimates.append(
                    [b.auc(y[te], p[m]) for m in ["mirror", "odd", "oriented"]]
                )
            print(pct, k, n, np.asarray(estimates)[-1, :, 0], flush=True)
        result.append((pct, np.mean(ns), np.asarray(estimates)))
    rows = []
    study = [r for r in result if r[0] >= 10]
    x = np.log2([r[1] for r in study])
    slope = np.polyfit(x, np.stack([r[2].mean(0).ravel() for r in study]), 1)[
        0
    ].reshape(3, -1)
    for pct, n, a in result:
        for k, method in enumerate(["mirror_proxy", "MR_odd", "oriented"]):
            rows.append(
                dict(
                    method=method,
                    percent=pct,
                    mean_articles=n,
                    sd=a[:, k, 0].std(ddof=1),
                    **ci(a[:, k].mean(0)),
                    **ci(slope[k], "slope"),
                )
            )
    pd.DataFrame(rows).to_csv(OUT / "volume.csv", index=False)


if __name__ == "__main__":
    main()
