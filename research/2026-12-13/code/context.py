"""Orientation-controlled retrieval and the information in three held-out anchors."""

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from sklearn.metrics import roc_auc_score
from inputs import CACHE, OUT, SEED, common, fp, fingerprints
from stats_or import Bootstrap, ci


def orientation(d, features, reflect):
    raw = pd.concat(
        [pd.read_parquet(CACHE / f"neighbors_enantiomer{k}.parquet") for k in range(5)],
        ignore_index=True,
    )
    p = raw[raw["first"]]
    blocks = []
    for k in reversed(range(5)):
        v = p.dropna(subset=[f"i{k}"])[["idx", f"i{k}", f"o{k}"]].copy()
        v.columns = ["idx", "inside", "outside"]
        blocks.append(v)
    triples = pd.concat(blocks).drop_duplicates("idx").set_index("idx").sort_index()
    sim = DataStructs.TanimotoSimilarity
    for col in ["inside", "outside"]:
        j = triples[col].astype(int).to_numpy()
        triples[col] = d.sign.to_numpy()[j]
        triples[col + "_dir"] = np.sign(
            [
                sim(features[i], features[k]) - sim(reflect[i], features[k])
                for i, k in zip(d.index.get_indexer(triples.index), j)
            ]
        )
    rows = []
    for label, sub in [
        ("complete", triples),
        ("informative", triples[triples.inside_dir * triples.outside_dir != 0]),
    ]:
        b = Bootstrap(d.article.loc[sub.index])
        y = d.sign.loc[sub.index]
        stats = dict(
            subset=label, n=len(sub), articles=d.article.loc[sub.index].nunique()
        )
        gaps = {}
        for col in ["inside", "outside"]:
            direction = sub[col + "_dir"]
            for k in [-1, 0, 1]:
                stats[f"{col}_{k}"] = (direction == k).sum()
            for kind, p in [
                ("raw", sub[col]),
                ("aligned", 0.5 + (sub[col] - 0.5) * direction),
            ]:
                val = b.auc(y, p)
                stats.update(ci(val, col + "_" + kind))
                gaps[kind] = gaps.get(kind, 0) + (1 if col == "inside" else -1) * val
        att = gaps["raw"] - gaps["aligned"]
        stats.update(
            ci(gaps["raw"], "gap"),
            **ci(gaps["aligned"], "remaining"),
            **ci(att, "attenuation"),
            **ci(att / gaps["raw"], "removed"),
        )
        rows.append(stats)
    pd.DataFrame(rows).to_csv(OUT / "orientation.csv", index=False)


def anchors(d, chiral, mirror):
    rng = np.random.default_rng(SEED)
    achiral = fingerprints(d, False)
    s = d.sign.to_numpy()
    ids = d.ik_block1.to_numpy()
    pred = pd.read_parquet(CACHE / "scores.parquet").mirror.loc[d.index].to_numpy()
    rows = []
    for ix in d.groupby("article").indices.values():
        if len(ix) < 4:
            continue
        for i in ix:
            pool = ix[ids[ix] != ids[i]]
            if len(pool) < 3:
                continue
            j = np.stack([rng.choice(pool, size=3, replace=False) for _ in range(5)])

            def sim(a, b):
                return np.array(
                    DataStructs.BulkTanimotoSimilarity(a[i], [b[k] for k in j.ravel()])
                ).reshape(5, 3)

            aa = sim(achiral, achiral)
            cc = sim(chiral, chiral)
            rev = sim(mirror, chiral)
            votes = s[j]
            frac = votes.mean(1)

            def weighted(x, v):
                return np.average(v, axis=1, weights=np.exp(5 * x))

            adjusted = 0.5 + (votes - 0.5) * np.sign(cc - rev)
            for k in range(5):
                rows.append(
                    (
                        d.index[i],
                        k,
                        frac[k],
                        float(frac[k] > 0.5),
                        weighted(cc, votes)[k],
                        weighted(aa, votes)[k],
                        weighted(np.maximum(cc, rev), adjusted)[k],
                        0.5 * (frac[k] + pred[i]),
                        pred[i],
                    )
                )
    z = pd.DataFrame(
        rows,
        columns=[
            "idx",
            "draw",
            "fraction",
            "majority",
            "chiral",
            "achiral",
            "aligned",
            "blend",
            "unanchored",
        ],
    )
    z.to_parquet(CACHE / "anchors.parquet")
    t = pd.read_parquet(CACHE / "unit_table.parquet")
    res = []
    for endpoint in ("sign", "pair"):
        idx = z.idx.unique()
        if endpoint == "pair":
            idx = idx[t.mirror_idx.loc[idx].isin(idx)]
        sub = d.loc[idx]
        groups = sub.article if endpoint == "sign" else sub.component
        b = Bootstrap(groups)
        est = {}
        for col in z.columns[2:]:
            draws = []
            for _, g in z.groupby("draw"):
                score = g.set_index("idx").loc[idx, col]
                v = b.auc(sub.sign, score)
                assert abs(v[0] - roc_auc_score(sub.sign, score)) < 1e-10
                draws.append(v)
            est[col] = np.mean(draws, axis=0)
            res.append(
                dict(
                    endpoint=endpoint,
                    model=col,
                    n=len(sub),
                    articles=sub.article.nunique(),
                    sd_draws=np.std(np.array(draws)[:, 0], ddof=1),
                    **ci(est[col]),
                    **ci(est[col] - est["fraction"], "over_fraction"),
                    **(
                        ci(est[col] - est["majority"], "over_majority")
                        if "majority" in est
                        else {}
                    ),
                )
            )
            print(endpoint, col, est[col][0], flush=True)
    pd.DataFrame(res).to_csv(OUT / "anchors.csv", index=False)


if __name__ == "__main__":
    d = pd.read_parquet(CACHE / "cohort.parquet")
    chiral = fingerprints(d, True)
    gen = fp(True)
    mirror = [
        gen.GetFingerprint(Chem.MolFromSmiles(common.mirror_smiles(s)))
        for s in d.smiles
    ]
    orientation(d, chiral, mirror)
    anchors(d, chiral, mirror)
