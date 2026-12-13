"""One common anchor panel per paper and draw. Each data point is a measured pair."""

import numpy as np
import pandas as pd
from rdkit import DataStructs
from inputs import CACHE, OUT, SEED, fingerprints
from stats_or import Bootstrap, ci


def main():
    d = pd.read_parquet(CACHE / "cohort.parquet")
    t = pd.read_parquet(CACHE / "unit_table.parquet")
    p = pd.read_parquet(CACHE / "scores.parquet").mirror.loc[d.index].values
    mate = d.index.get_indexer(t.mirror_idx.loc[d.index])
    s = d.sign.values
    assert all(mate[mate[i]] == i for i in np.flatnonzero(mate >= 0))
    fp = fingerprints(d, True)
    rng = np.random.default_rng(SEED)
    pairs = []
    for art, ix in d.groupby("article").indices.items():
        pos = ix[(s[ix] == 1) & np.isin(mate[ix], ix) & (s[mate[ix]] == 0)]
        if not len(pos):
            continue
        blocks = d.ik_block1.to_numpy()[ix]
        pools = [ix[blocks == block] for block in np.unique(blocks)]
        if len(pools) < 4:
            continue
        for k in range(20):
            anchors = [
                rng.choice(pools[j]) for j in rng.choice(len(pools), 3, replace=False)
            ]
            banned = set(d.ik_block1.iloc[anchors])
            vote = s[anchors] - 0.5
            for i in pos:
                j = mate[i]
                if d.ik_block1.iat[i] in banned:
                    continue
                assert d.ik_block1.iat[j] not in banned
                # In a measured pair, the opposite structure is the synthetic mirror
                # of the query. No measured response enters the score from either.
                a, b = [
                    np.array(
                        DataStructs.BulkTanimotoSimilarity(
                            fp[h], [fp[v] for v in anchors]
                        )
                    )
                    for h in (i, j)
                ]
                plain = np.average(vote, weights=np.exp(5 * a)) - np.average(
                    vote, weights=np.exp(5 * b)
                )
                oriented = 2 * np.average(
                    vote * np.sign(a - b), weights=np.exp(5 * np.maximum(a, b))
                )
                pairs.append(
                    dict(
                        article=art,
                        component=d.component.iat[i],
                        draw=k,
                        pos=d.index[i],
                        neg=d.index[j],
                        chiral=plain,
                        aligned=oriented,
                        mirror=p[i] - p[j],
                        fraction=0.0,
                        achiral=0.0,
                    )
                )
    z = pd.DataFrame(pairs)
    z.to_parquet(CACHE / "panels.parquet")
    # Missing pair/draw entries are not zero votes. Resample the same components each draw.
    keys = z.drop_duplicates("pos").set_index("pos")
    b = Bootstrap(keys.component)
    rows = []
    for m in ["mirror", "chiral", "fraction", "achiral", "aligned"]:
        gap = z.pivot(index="pos", columns="draw", values=m).loc[keys.index].to_numpy()
        correct = np.where(
            np.isfinite(gap), (gap > 1e-12) + 0.5 * (np.abs(gap) <= 1e-12), np.nan
        )
        estimates = np.array([b.mean(values) for values in correct.T])
        v = estimates.mean(0)
        if m == "mirror":
            ref = v
        informative = np.abs(gap) > 1e-12
        rows.append(
            dict(
                method=m,
                n_pairs=len(keys),
                articles=z.article.nunique(),
                components=z.component.nunique(),
                pair_draws=len(z),
                min_draw=z.groupby("draw").size().min(),
                max_draw=z.groupby("draw").size().max(),
                ties=len(z) - informative.sum(),
                sd_draws=np.std(estimates[:, 0], ddof=1),
                **ci(v, "concordance"),
                **ci(v - ref, "gain"),
            )
        )
    pd.DataFrame(rows).to_csv(OUT / "panels.csv", index=False)


if __name__ == "__main__":
    main()
