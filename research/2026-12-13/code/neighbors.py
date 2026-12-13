"""Independent weighted 5-NN reproduction and paired common-support experiment."""

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from inputs import CACHE, OUT, common, units, SEED
from sample import similarities
from stats_or import Bootstrap, ci

BINS = np.float32([0, 0.4, 0.5, 0.6, 0.7, 1.01])


def top(sim, ix):
    # Retain increasing release index at a tied cutoff, independent of measured sign.
    if len(ix) > 5:
        v = sim[ix]
        cutoff = np.partition(v, -5)[-5]
        ix = ix[v >= cutoff]
    return ix[np.argsort(-sim[ix], kind="stable")[:5]]


def vote(y, sim, ix):
    if not len(ix):
        return np.nan
    w = sim[ix].astype(float)
    return np.average(y[ix], weights=w) if w.sum() else y[ix].mean()


def compute(d, full):
    sim, stereo = (similarities(d, c) for c in (False, True))
    y = d.sign.to_numpy()
    paper = pd.factorize(d.article)[0]
    scaf = pd.factorize(d.scaffold)[0]
    seen = set()
    jobs = [(s, k) for s in ["article", "enantiomer"] for k in range(5)]
    jobs += [(s, 0) for s in ["scaffold", "random", "time"]]
    files = []
    for s, k in jobs:
        file = CACHE / f"neighbors_{s}{k}.parquet"
        files.append(file)
        if file.exists():
            if s == "enantiomer":
                seen.update(pd.read_parquet(file).idx)
            continue
        train = np.flatnonzero(common.train_mask(full, s, k)[d.index])
        test = np.flatnonzero(common.split_mask(full, s, k)[d.index])
        if s == "article":
            assert not set(d.ik_block1.iloc[test]).intersection(d.ik_block1.iloc[train])
            assert not set(paper[test]).intersection(paper[train])
        sc = d.iloc[train].groupby("scaffold").sign.mean()
        rows = []
        for i in test:
            a, c = sim[i], stereo[i]
            same = paper[train] == paper[i]
            inside, outside = train[same], train[~same]
            inn, ext = top(a, inside), top(a, outside)
            j = d.index[i]
            row = dict(
                idx=j,
                split=s,
                seed=k,
                first=s == "enantiomer" and j not in seen,
                n_train=len(train),
                y=y[i],
                article=d.article.iat[i],
                max_other=a[ext[0]],
                other=vote(y, a, ext),
                same=vote(y, a, inn),
                all=vote(y, a, top(a, train)),
                chiral=vote(y, c, top(c, train)),
                scaffold=sc.get(d.scaffold.iat[i], np.nan),
            )
            if len(inn):
                row["max_same"] = a[inn[0]]
            if row["first"] and len(inn):
                # Separate controls: matched natural maxima vs retrieval restricted to each bin.
                row.update(
                    sc_in=int(scaf[i] == scaf[inn[0]] and bool(d.scaffold.iat[i])),
                    sc_out=int(scaf[i] == scaf[ext[0]] and bool(d.scaffold.iat[i])),
                )
                left, right = a[inside], a[outside]
                for b, (lo, hi) in enumerate(zip(BINS, BINS[1:])):
                    if lo > left.max() or lo > right.max():
                        break
                    x = inside[(left >= lo) & (left < hi)]
                    z = outside[(right >= lo) & (right < hi)]
                    if not len(x) or not len(z):
                        continue
                    row[f"in{b}"] = vote(y, a, top(a, x))
                    row[f"out{b}"] = vote(y, a, top(a, z))
                    # Highest same-paper similarity with a match in this bin; closest other.
                    for u in x[np.argsort(-a[x], kind="stable")]:
                        delta = np.abs(a[z] - a[u])
                        m = delta.argmin()
                        if delta[m] <= 0.0100001:
                            row[f"i{b}"], row[f"o{b}"] = u, z[m]
                            break
            if s == "enantiomer":
                seen.add(j)
            rows.append(row)
        pd.DataFrame(rows).to_parquet(file)
        print(file, flush=True)
    return pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)


def reproduce(df, d):
    out = []
    for (s, k), p in df.groupby(["split", "seed"]):

        def auc(col, sub=p):
            q = sub.dropna(subset=[col])
            return roc_auc_score(q.y, q[col]) if q.y.nunique() == 2 else np.nan

        hi = p[p.max_same >= 0.55]
        pairs = pd.read_parquet(
            CACHE / "unit_table.parquet", columns=["mirror_idx"]
        ).mirror_idx
        both = p[pairs.loc[p.idx].isin(p.idx).to_numpy()]
        out.append(
            dict(
                split=s,
                seed=k,
                n=len(p),
                train=p.n_train.iloc[0],
                same_share=p.same.notna().mean(),
                hi_share=len(hi) / len(p),
                med_in=p.max_same.median(),
                med_out=p.max_other.median(),
                same_auc=auc("same"),
                other_auc=auc("other"),
                all_auc=auc("all"),
                same_hi=auc("same", hi),
                other_hi=auc("other", hi),
                chiral=auc("chiral"),
                pair_chiral=auc("chiral", both),
                sc_share=p.scaffold.notna().mean(),
                sc_auc=roc_auc_score(p.y, p.scaffold.fillna(0.5)),
            )
        )
    pd.DataFrame(out).to_csv(OUT / "knn.csv", index=False)
    r = df[df.split == "article"].set_index("idx").loc[d.index]
    assert np.allclose(d.sim, r.max_other)
    r[["all", "chiral"]].to_parquet(CACHE / "article_nn.parquet")


def compare(df, d):
    p = df[df["first"]].copy()
    assert p.idx.is_unique
    bs = Bootstrap(p.article)
    a, b = bs.auc(p.y, p["all"]), bs.auc(p.y, p.other)
    results = [
        dict(
            design="ban",
            bin="all",
            n=len(p),
            articles=p.article.nunique(),
            **ci(a, "unrestricted"),
            **ci(b, "other"),
            **ci(a - b, "gap"),
            **ci((a - b) / (a - 0.5), "fraction"),
        )
    ]

    def contrast(name, label, sub, x="same", z="other"):
        sub = sub.dropna(subset=[x, z])
        if len(sub) < 2 or sub.y.nunique() < 2:
            return
        boot = Bootstrap(sub.article)
        a, b = boot.auc(sub.y, sub[x]), boot.auc(sub.y, sub[z])
        results.append(
            dict(
                design=name,
                bin=label,
                n=len(sub),
                articles=sub.article.nunique(),
                **ci(a, "same"),
                **ci(b, "other"),
                **ci(a - b, "gap"),
                avg_in=sub.max_same.mean(),
                avg_out=sub.max_other.mean(),
            )
        )

    ok = p.dropna(subset=["same"]).copy()
    contrast("available", "all", ok)
    for match in [0, 1]:
        contrast("scaffold", match, ok[(ok.sc_in == match) & (ok.sc_out == match)])
    matched = []
    for k, (lo, hi) in enumerate(zip(BINS, BINS[1:])):
        ix = ok.max_same.between(lo, hi, inclusive="left") & ok.max_other.between(
            lo, hi, inclusive="left"
        )
        contrast("maxima", k, ok[ix])
        contrast("in_bin", k, ok, f"in{k}", f"out{k}")
        m = ok.dropna(subset=[f"i{k}", f"o{k}"]).copy()
        x, z = [m[f"{j}{k}"].astype(int).values for j in ["i", "o"]]
        m["same"], m["other"] = d.sign.values[x], d.sign.values[z]
        m["inside"], m["outside"] = x, z
        q = d.index.get_indexer(m.idx)
        sim = similarities(d, False)
        m["max_same"], m["max_other"] = sim[q, x], sim[q, z]
        assert np.max(np.abs(m.max_same - m.max_other)) < 0.010001
        contrast("caliper", k, m)
        matched.append(m)
    # Each query only once for pooled sensitivity, preferring the highest shared bin.
    m = pd.concat(matched).drop_duplicates("idx", keep="last")
    contrast("caliper", "pooled", m)
    q = d.loc[m.idx].reset_index(drop=True)
    ix = [
        d.iloc[m[col].to_numpy()].reset_index(drop=True)
        for col in ("inside", "outside")
    ]
    for name, fn in {
        "solvent": lambda v: v.solvent == q.solvent,
        "temperature": lambda v: (v["T"] - q["T"]).abs() <= 3,
        "concentration": lambda v: (v.conc / q.conc).between(0.5, 2),
        "magnitude": lambda v: (v.value / q.value).abs().between(0.5, 2),
        "scaffold_equal": lambda v: (v.scaffold == q.scaffold) & q.scaffold.ne(""),
    }.items():
        contrast("conditional", name, m[(fn(ix[0]) & fn(ix[1])).to_numpy()])
    pd.DataFrame(results).to_csv(OUT / "matched.csv", index=False)


def series(d):
    sim = similarities(d, False)
    g = d.groupby("ik_block1").inchikey.nunique()
    s = d.groupby("scaffold").sign.agg(["size", "mean"])
    s = s[s["size"].between(5, 40)]
    purity = np.maximum(s["mean"], 1 - s["mean"])
    rng = np.random.default_rng(SEED)
    within = []
    for ix in d.groupby("article").indices.values():
        if len(ix) >= 6:
            a, b = np.triu_indices(len(ix), 1)
            j = rng.choice(len(a), min(24, len(a)), replace=False)
            within.extend(sim[ix[a[j]], ix[b[j]]])
    a, b = rng.integers(len(d), size=(2, 9000))
    other = d.article.values[a] != d.article.values[b]
    import itertools

    shared = set()
    for articles in d.groupby("ik_block1").article.unique():
        shared.update(itertools.combinations(sorted(articles), 2))
    assert d.groupby("ik_block1").component.nunique().max() == 1
    assert d.groupby("article").component.nunique().max() == 1
    pd.Series(
        dict(
            n=len(d),
            articles=d.article.nunique(),
            positive=d.sign.mean(),
            block1=len(g),
            one_isomer=g.eq(1).mean(),
            single_units=d.ik_block1.isin(g[g == 1].index).mean(),
            scaffolds=len(s),
            purity=purity.mean(),
            pure80=np.mean(purity >= 0.8),
            unanimous=np.mean(purity == 1),
            shared_article_pairs=len(shared),
            within_n=len(within),
            within=np.mean(within),
            cross_n=8000,
            cross=sim[a[other][:8000], b[other][:8000]].mean(),
            mean_size=d.article.value_counts().mean(),
            median_size=d.article.value_counts().median(),
            alpha_lt5=(d.value.abs() < 5).mean(),
            alpha_lt10=(d.value.abs() < 10).mean(),
            rot3=(d.rotors >= 3).mean(),
            rot6=(d.rotors >= 6).mean(),
            median_rot=d.rotors.median(),
            median_centers=d.centers.median(),
        )
    ).to_csv(OUT / "series.csv", header=["value"])


if __name__ == "__main__":
    d = pd.read_parquet(CACHE / "cohort.parquet")
    df = compute(d, units())
    reproduce(df, d)
    series(d)
    compare(df, d)
