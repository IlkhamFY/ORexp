"""Every repeated assignment, no excluded training structures in distance calculation."""

import numpy as np
import pandas as pd
from rdkit import DataStructs
from inputs import PRED, CACHE, OUT, units, fingerprints
from sample import similarities
from stats_or import Bootstrap, ci


def main():
    d = pd.read_parquet(CACHE / "cohort.parquet")
    full = units()
    w = full[full.withheld]
    sim = similarities(d, False)
    cols = [f"fold_article_r{k}" for k in range(5)]
    folds = d[cols].to_numpy()
    wf = w[cols].to_numpy()
    remote = np.ones(folds.shape, bool)
    a, b = fingerprints(d), fingerprints(w)
    for i, arr in enumerate(sim):
        near = np.float32(DataStructs.BulkTanimotoSimilarity(a[i], b)) >= 0.4
        remote[i] = (folds[arr >= 0.4] == folds[i]).all(0) & (wf[near] == folds[i]).all(
            0
        )
    assert np.array_equal(
        remote[:, 0], pd.read_parquet(CACHE / "support.parquet").all_sim < 0.4
    )
    r = pd.read_parquet(PRED / "preds_extra_lgbm.parquet")
    rows = []
    for kind in ["per_repeat", "always"]:
        estimates = []
        for k in range(5):
            ix = remote[:, k] if kind == "per_repeat" else remote.all(1)
            sub = d[ix]
            p = r[r.split == f"article_r{k}"].set_index("idx").loc[sub.index]
            boot = Bootstrap(sub.component)
            x, y = [boot.auc(sub.sign, p[col]) for col in ["p_aug", "p_achiral"]]
            estimates.append([x, y])
            rows.append(
                dict(
                    subset=kind,
                    repeat=k,
                    n=len(sub),
                    articles=sub.article.nunique(),
                    **ci(x),
                    **ci(y, "achiral"),
                    **ci(x - y, "gain"),
                )
            )
        if kind == "always":
            x, y = np.mean(estimates, axis=0)
            rows.append(
                dict(
                    subset=kind,
                    repeat="mean",
                    n=len(sub),
                    articles=sub.article.nunique(),
                    **ci(x),
                    **ci(y, "achiral"),
                    **ci(x - y, "gain"),
                )
            )
    pd.DataFrame(rows).to_csv(OUT / "stability.csv", index=False)


if __name__ == "__main__":
    main()
