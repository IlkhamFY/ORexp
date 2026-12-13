"""Restricted evaluation, analog support, within-article and paired contrasts."""

import pandas as pd
import numpy as np
from rdkit import DataStructs
from sklearn.isotonic import IsotonicRegression
from sklearn.metrics import roc_auc_score
from inputs import units, fingerprints, PRED, CACHE, OUT
from stats_or import Bootstrap, ci


def distances(d):
    src = units()
    other = src[src.withheld]
    f, g = fingerprints(d), fingerprints(other)
    max_w = []
    for k in sorted(d.fold.unique()):
        train = src[src.fold_article_r0 != k]
        use = [g[j] for j in np.flatnonzero(other.fold_article_r0.to_numpy() != k)]
        test = d[d.fold == k]
        sim = [
            max(DataStructs.BulkTanimotoSimilarity(f[j], use))
            for j in np.flatnonzero(d.fold.to_numpy() == k)
        ]
        max_w.append(
            pd.DataFrame(
                {
                    "withheld_sim": sim,
                    "scaffold_seen": test.scaffold.isin(train.scaffold)
                    & test.scaffold.ne(""),
                },
                index=test.index,
            )
        )
    support = pd.concat(max_w).loc[d.index]
    support["all_sim"] = np.maximum(d.sim, support.withheld_sim.astype("float32"))
    support.to_parquet(CACHE / "support.parquet")
    return support


def restriction(d, p, t, split):
    ee = d.ee_text.fillna("").str.strip().eq("")
    solvent = d.solvent.isin(["chloroform", "methanol"])
    large = d.value.abs() >= 10
    pair = t.mirror_idx.loc[d.index].isin(t.index[t.sign.notna()])
    rows = []
    for endpoint, base in [("sign", large | ~large), ("pair", pair)]:
        g = d.component if endpoint == "pair" else d.article
        b = Bootstrap(g[base])
        y = d.sign[base]
        score = p[base]
        ref = b.auc(y, score)
        for name, ix in {
            "all": base,
            "abs10": large,
            "blank_ee": ee,
            "solvents": solvent,
            "abs10_blank": large & ee,
            "joint": large & ee & solvent,
        }.items():
            a = ref if name == "all" else b.auc(y, score, ix[base])
            rows.append(
                dict(
                    split=split,
                    endpoint=endpoint,
                    subset=name,
                    n=(base & ix).sum(),
                    clusters=g[base & ix].nunique(),
                    **ci(a),
                    **ci(a - ref, "lift"),
                )
            )
    return rows


def subgroups(d, p):
    size = d.article.map(d.article.value_counts())

    def bins(v, cuts):
        return (
            pd.cut(v, [-np.inf] + cuts + [np.inf], right=False)
            .astype(str)
            .fillna("unknown")
        )

    groups = {
        "magnitude": bins(d.value.abs(), [5, 10, 25, 50, 100, 200]),
        "centers": bins(d.centers, [2, 3, 4, 5, 7]),
        "heavy": bins(d.heavy, [15, 20, 25, 30, 40]),
        "solvent": d.solvent.where(
            d.solvent.isin(d.solvent.value_counts().index[:6]), "other"
        ),
        "year": bins(d.year, [2015, 2020, 2022, 2024, 2026]),
        "size": bins(size, [2, 5, 10, 20, 40]),
    }
    tables = []
    for group, labels in groups.items():
        rows = []
        sortby = {
            "centers": d.centers,
            "magnitude": d.value.abs(),
            "heavy": d.heavy,
            "size": size,
            "year": d.year,
        }
        for label, sub in d.groupby(labels, dropna=False):
            i = sub.index
            b = Bootstrap(sub.article)
            a = b.auc(sub.sign, p.loc[i, "mirror"])
            rows.append(
                dict(
                    axis=group,
                    level=label,
                    n=len(i),
                    articles=sub.article.nunique(),
                    midpoint=sortby[group].loc[i].median()
                    if group in sortby
                    else np.nan,
                    **ci(a),
                )
            )
        table = pd.DataFrame(rows).sort_values("midpoint")
        if group in ("magnitude", "centers"):
            table["isotonic"] = IsotonicRegression().fit_transform(
                table.midpoint, table.auc, sample_weight=table.n
            )
        tables.append(table)
    pd.concat(tables).to_csv(OUT / "subgroups.csv", index=False)


def transfer(d, p, t):
    u = d.join(pd.read_parquet(CACHE / "article_nn.parquet").add_prefix("nn_"))
    u = u.join(p)
    sim = u.sim
    far = u.all_sim < 0.4
    rows = []
    bins = {
        "all": sim >= 0,
        "public<.4": sim < 0.4,
        "public>=.55": sim >= 0.55,
        "public>=.7": sim >= 0.7,
        "strict<.4": far,
        "strict<.4_no_scaffold": far & ~u.scaffold_seen,
        "strict<.4_ring_novel": far & ~u.scaffold_seen & u.scaffold.ne(""),
        "strict<.4_components": far,
        "strict<.4_pair": far & t.mirror_idx.loc[u.index].isin(u[far].index),
        "all_pair": t.mirror_idx.loc[u.index].isin(u.index),
    }
    edges = [0, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7, 1.01]
    for lo, hi in zip(edges, edges[1:]):
        bins[f"{lo}-{hi}"] = (sim >= lo) & (sim < hi)
    for name, mask in bins.items():
        v = u[mask]
        axis = "component" if name.endswith(("components", "pair")) else "article"
        b = Bootstrap(v[axis])
        ref = b.auc(v.sign, v.achiral)
        models = ["achiral", "mirror"]
        if not name.startswith("strict") or name == "strict<.4":
            models += ["chiral", "nn_chiral", "dm", "3D", "3Danti"]
        for m in models:
            ok = v[m].notna()
            a = b.auc(v.sign, v[m]) if m != "achiral" else ref
            delta = a - ref if ok.all() else a - b.auc(v.sign, v.achiral, ok)
            rows.append(
                dict(
                    stratum=name,
                    model=m,
                    n=ok.sum(),
                    articles=v.article[ok].nunique(),
                    clusters=v[axis][ok].nunique(),
                    median_sim=v.sim[ok].median(),
                    **ci(a),
                    **ci(delta, "over_achiral"),
                )
            )
        print(name, len(v), flush=True)
    pd.DataFrame(rows).to_csv(OUT / "support.csv", index=False)
    # One vote per mixed-sign article, not one vote per positive-negative pair.
    rows = []
    for name, mask in [("all", sim >= 0), ("strict<.4", far)]:
        v = u[mask]
        groups = [g for _, g in v.groupby("article") if g.sign.nunique() == 2]
        b = Bootstrap([g.article.iloc[0] for g in groups])
        for m in ["achiral", "chiral", "mirror"]:
            scores = [roc_auc_score(g.sign, g[m]) for g in groups]
            rows.append(
                dict(
                    stratum=name,
                    model=m,
                    metric="macro",
                    n=sum(map(len, groups)),
                    groups=len(groups),
                    **ci(b.mean(scores)),
                )
            )
        ix = v.index
        pos = ix[(v.sign == 1) & t.mirror_idx.loc[ix].isin(ix)]
        pos = pos[t.sign.loc[t.mirror_idx.loc[pos]].values == 0]
        neg = t.mirror_idx.loc[pos].values
        b = Bootstrap(v.component.loc[pos])
        for m in ["achiral", "chiral", "mirror"]:
            delta = v.loc[pos, m].values - v.loc[neg, m].values
            rows.append(
                dict(
                    stratum=name,
                    model=m,
                    metric="within_pair",
                    n=len(pos),
                    groups=v.component.loc[pos].nunique(),
                    **ci(b.mean((delta > 0) + 0.5 * (delta == 0))),
                )
            )
    pd.DataFrame(rows).to_csv(OUT / "within.csv", index=False)


if __name__ == "__main__":
    d = pd.read_parquet(CACHE / "cohort.parquet")
    p = pd.read_parquet(CACHE / "scores.parquet").loc[d.index]
    t = pd.read_parquet(CACHE / "unit_table.parquet")
    d = d.join(distances(d))
    rows = restriction(d, p.mirror, t, "article")
    fp = pd.read_parquet(PRED / "preds_fp_all.parquet")
    fp = fp[fp.split == "enantiomer"].drop_duplicates("idx").set_index("idx")
    sub = d.loc[d.index.intersection(fp.index)]
    rows += restriction(sub, fp.p_sign_aug.loc[sub.index], t, "enantiomer_first")
    pd.DataFrame(rows).to_csv(OUT / "restrictions.csv", index=False)
    subgroups(d, p)
    transfer(d, p, t)
