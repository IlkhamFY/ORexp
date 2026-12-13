"""H10. Lock the head; change training assignments, calendar period and feature map."""

from collections import Counter
import itertools
import numpy as np
import pandas as pd
from rdkit import Chem
from scipy import sparse
from sklearn.preprocessing import normalize
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from inputs import CACHE, PRED, OUT, common, SEED, fp
from alignment import features, exterior
from stats_or import Bootstrap, ci


def signed_counts(d):
    gen = fp(True)
    vocab = {}
    values, cols, ptr = [], [], [0]
    for smi in d.smiles:

        def count(s):
            return gen.GetSparseCountFingerprint(
                Chem.MolFromSmiles(s)
            ).GetNonzeroElements()

        v = Counter(count(smi))
        v.subtract(count(common.mirror_smiles(smi)))
        for k, x in v.items():
            if x:
                cols.append(vocab.setdefault(k, len(vocab)))
                values.append(x)
        ptr.append(len(cols))
    return normalize(
        sparse.csr_matrix(
            (np.array(values, float), cols, ptr), shape=(len(d), len(vocab))
        )
    )


def fit(x, d, s, k):
    test = common.split_mask(d, s, k)
    train = common.train_mask(d, s, k)
    if s != "time":
        assert not set(d.component[train]).intersection(d.component[test])
    model = LogisticRegression(
        C=1, solver="liblinear", fit_intercept=False, random_state=SEED, max_iter=500
    )
    model.fit(x[train], d.sign[train])
    assert model.n_iter_.max() < 500
    score = model.predict_proba(x[test])[:, 1]
    assert np.allclose(
        score + model.predict_proba(-x[test])[:, 1], 1, atol=1e-12, rtol=0
    )
    return pd.Series(score, index=d.index[test])


def predict(d):
    r = pd.read_parquet(PRED / "preds_extra_lgbm.parquet")
    scores = {}
    for method, fn in [("oriented", features), ("signed_counts", signed_counts)]:
        x = fn(d)
        for split in [f"article_r{i}" for i in range(5)] + ["time"]:
            path = CACHE / f"{method}_{split}.parquet"
            if not path.exists():
                p = pd.concat(
                    [fit(x, d, split, k) for k in range(1 if split == "time" else 5)],
                    verify_integrity=True,
                )
                p.sort_index().to_frame("p").to_parquet(path)
            scores.setdefault(split, {})[method] = pd.read_parquet(path).p
            print(method, split, flush=True)
        del x
    for s, p in scores.items():
        ref = r[(r.split == s) & r.idx.isin(d.index)]
        for seed, g in ref.groupby("seed"):
            p[f"mirror{seed}" if s == "time" else "mirror"] = g.set_index("idx").p_aug
        a = pd.DataFrame(p)
        assert not a.isna().any().any()
        if s == "article_r0":
            assert np.allclose(
                a.oriented,
                pd.read_parquet(CACHE / "alignment.parquet").oriented.loc[a.index],
            )
        a.to_parquet(CACHE / f"validation_{s}.parquet")


def main():
    d = pd.read_parquet(CACHE / "cohort.parquet").join(
        pd.read_parquet(CACHE / "support.parquet")
    )
    t = pd.read_parquet(CACHE / "unit_table.parquet")
    rng = np.random.default_rng(SEED)
    ncheck = 500
    for s in d.smiles.iloc[rng.choice(len(d), ncheck, replace=False)]:
        m = Chem.MolFromSmiles(s)
        alt = Chem.RenumberAtoms(m, rng.permutation(m.GetNumAtoms()).tolist())
        assert exterior(s) == exterior(Chem.MolToSmiles(alt, canonical=False))
    predict(d)
    article = Bootstrap(d.component)
    rows, folds, stereo = [], [], []
    runs = []
    for s in [f"article_r{i}" for i in range(5)] + ["time"]:
        a = pd.read_parquet(CACHE / f"validation_{s}.parquet")
        sub = d.loc[a.index]
        b = Bootstrap(sub.component) if s == "time" else article
        assert sub.index.is_monotonic_increasing
        if s != "time":
            assert sub.index.equals(d.index)
        pair = t.mirror_idx.loc[sub.index].isin(sub.index)
        for k in range(1 if s == "time" else 5):
            mask = common.split_mask(sub, s, k)
            for m in a:
                folds.append(
                    dict(
                        split=s,
                        fold=k,
                        model=m,
                        n=mask.sum(),
                        auc=roc_auc_score(sub.sign[mask], a[m][mask]),
                        pair_auc=roc_auc_score(
                            sub.sign[mask & pair], a[m][mask & pair]
                        ),
                    )
                )
        for label, ix in {"all": np.ones(len(sub), bool), "pair": pair}.items():
            est = {m: b.auc(sub.sign, a[m], ix) for m in a}
            ref = np.mean([v for m, v in est.items() if m.startswith("mirror")], axis=0)
            for m, v in [
                ("mirror_mean", ref),
                ("oriented", est["oriented"]),
                ("signed_counts", est["signed_counts"]),
            ]:
                rows.append(
                    dict(
                        split=s,
                        endpoint=label,
                        model=m,
                        n=ix.sum(),
                        components=sub.component[ix].nunique(),
                        **ci(v),
                        **ci(v - ref, "gain"),
                        **ci(v - est["signed_counts"], "over_counts"),
                    )
                )
            if s not in ("article_r0", "time") and label == "all":
                runs.append([est["oriented"], ref, est["signed_counts"]])
        if s == "article_r0":
            checks(a, d, t, stereo)
    v, ref, ctrl = np.mean(runs, axis=0)
    rows.append(
        dict(
            split="article_r1:4",
            endpoint="all",
            model="oriented",
            n=len(d),
            components=d.component.nunique(),
            **ci(v),
            **ci(v - ref, "gain"),
            **ci(v - ctrl, "over_counts"),
        )
    )
    pd.DataFrame(rows).assign(renumber_checks=ncheck).to_csv(
        OUT / "validation.csv", index=False
    )
    pd.DataFrame(folds).to_csv(OUT / "validation_folds.csv", index=False)
    pd.DataFrame(stereo).to_csv(OUT / "validation_pairs.csv", index=False)


def checks(a, d, t, rows):
    pairs = np.array(
        [
            ij
            for ix in d.groupby(["ik_block1", "solvent"]).groups.values()
            for ij in itertools.combinations(ix, 2)
        ]
    )
    i, j = pairs.T
    en = t.mirror_idx.values[i] == j
    opp = t.sign.values[i] != t.sign.values[j]
    for kind, use in [("mirror", en), ("other", ~en)]:
        ix, jx = i[use & opp], j[use & opp]
        b = Bootstrap(d.component.loc[ix])
        for col in a:
            v = a[col]
            gap = (v.loc[ix].values - v.loc[jx].values) * (
                2 * d.sign.loc[ix].values - 1
            )
            exact = np.abs(v.loc[i[use]].values + v.loc[j[use]].values - 1)
            rows.append(
                dict(
                    family=kind,
                    model=col,
                    total=use.sum(),
                    opposite=len(ix),
                    component_count=d.component.loc[ix].nunique(),
                    both_complementary=(exact < 1e-10).sum(),
                    **ci(
                        b.mean((gap > 1e-12) + 0.5 * (abs(gap) <= 1e-12)), "concordance"
                    ),
                )
            )


if __name__ == "__main__":
    main()
