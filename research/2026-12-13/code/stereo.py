"""H5 and relative sign on ORexp v0.3. Run from research/2026-12-13."""

import itertools
import os
import time
from pathlib import Path

for _var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[_var] = "1"

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from stereo_features import DATA, FEATURES, descriptors, units

OUT = Path("results")
SEED, DRAWS = 20261213, 2000


def released(d):
    """Join by original idx, not by position among rows with available values."""
    pred = DATA / "predictions"
    f = pd.read_parquet(pred / "preds_extra_lgbm.parquet")
    f = (
        f.loc[f.split == "article_r0"]
        .set_index("idx", verify_integrity=True)
        .loc[d.index]
    )
    assert np.array_equal(f.fold, d.fold_article_r0)
    scores = {
        "ECFP_mirror": f.p_aug,
        "ECFP_chiral": f.p_chiral,
        "ECFP_achiral": f.p_achiral,
        "ECFP_posthoc": 0.5 + 0.5 * (f.p_chiral - f.p_chiral_mirror),
        "knn": f.p_knn,
        "knn_posthoc": 0.5 + 0.5 * (f.p_knn - f.p_knn_mirror),
    }
    for name, stem in [
        ("dm", "chemprop_dm_article"),
        ("cm", "chemprop_cm_article"),
        ("anti", "anti_antiart"),
        ("anti_CIP", "anti_anticipart"),
        ("chiro", "chiro_chart"),
        ("chiro_anti", "chiro_chartanti"),
    ]:
        folds = 5 if name == "dm" else 3
        g = pd.concat(
            [
                pd.read_parquet(pred / f"preds_{stem}_article_seed{k}.parquet")
                for k in range(folds)
            ]
        )
        g = g.set_index("idx", verify_integrity=True).reindex(d.index)
        assert g.seed.equals(
            d.fold_article_r0.where(d.fold_article_r0 < folds).astype(g.seed.dtype)
        )
        if name in ("dm", "cm"):
            scores[name] = g.signed_pred
            scores[name + "_posthoc"] = g.signed_pred - g.signed_pred_mirror
        else:
            scores[name] = g.p_sign
            if name == "chiro":
                scores[name + "_posthoc"] = 0.5 + 0.5 * (g.p_sign - g.p_sign_mirror)
    return pd.DataFrame(scores).reset_index(drop=True), f.reset_index(drop=True)


def knn(train, y, test):
    """Uniform 5-NN on standardized descriptors, include all boundary ties."""
    out = []
    norms = np.square(train).sum(axis=1)
    for first in range(0, len(test), 128):
        batch = test[first : first + 128]
        # Query norms are constant within each ranking.
        d2 = np.round(norms - 2 * (batch @ train.T), 10)
        nearest = d2 <= np.partition(d2, 4)[:, 4:5]
        out.append((nearest @ y) / nearest.sum(axis=1))
    return np.concatenate(out)


def absolute(d, data, checks):
    y = d.sign.to_numpy()
    fold = d.fold_article_r0.to_numpy()
    models = ("MR", "CIP", "unsigned")
    scores = pd.DataFrame(index=d.index)
    coefs = []
    reflected = {}
    for j, name in enumerate(models):
        unsigned = name == "unsigned"
        # Odd projection also removes order-of-addition roundoff in mirror pairs.
        x = data["x"][:, j]
        xm = data["xm"][:, j]
        x = np.round(0.5 * (x + xm if unsigned else x - xm), 10)
        reflected[name] = np.empty_like(y)
        if name == "MR":
            reflected["MR_knn_odd"] = np.empty_like(y)
        for k in range(5):
            te = fold == k
            train = x[~te]
            shift = train.mean(axis=0) if unsigned else 0.0
            scale = np.sqrt(np.square(train - shift).mean(axis=0))
            scaled = (x - shift) / np.where(scale > 1e-8, scale, 1.0)
            model = LogisticRegression(
                C=1, fit_intercept=unsigned, max_iter=2000, random_state=SEED
            )
            model.fit(scaled[~te], y[~te])
            assert model.n_iter_[0] < model.max_iter
            coefs.extend(
                {"fold": k, "model": name, "feature": f, "standardized_logit_weight": w}
                for f, w in zip(FEATURES, model.coef_[0], strict=True)
            )
            scores.loc[te, name] = model.predict_proba(scaled[te])[:, 1]
            reflected[name][te] = model.predict_proba(
                scaled[te] if unsigned else -scaled[te]
            )[:, 1]
            if name in ("MR", "unsigned"):
                p = knn(scaled[~te], y[~te], scaled[te])
                scores.loc[te, name + "_knn"] = p
                if name == "MR":
                    q = knn(scaled[~te], y[~te], -scaled[te])
                    scores.loc[te, "MR_knn_odd"] = 0.5 + 0.5 * (p - q)
                    reflected["MR_knn_odd"][te] = 0.5 + 0.5 * (q - p)
    for name, mirror in reflected.items():
        p = scores[name].to_numpy()
        err = np.abs(mirror - (p if name == "unsigned" else 1 - p))
        checks[name + "_max_probability_parity_error"] = err.max()
        checks[name + "_neutral_units"] = np.count_nonzero(p == 0.5)
        checks[name + "_strict_flips"] = np.count_nonzero((p > 0.5) != (mirror > 0.5))
        assert err.max() < 1e-10
    assert not scores.isna().any().any()
    pd.DataFrame(coefs).to_csv(OUT / "stereo_coefficients.csv", index=False)
    return scores


def pairs(d, data, f, checks):
    """Same solvent throughout; series pairs additionally within article."""
    block, comp, fold = (
        d[c].to_numpy() for c in ("ik_block1", "component", "fold_article_r0")
    )
    lookup = dict(zip(zip(d.smiles, d.solvent), d.index, strict=True))
    assert len(lookup) == len(d)
    partners = [
        lookup.get((s, l), -1) for s, l in zip(data["mirror"], d.solvent, strict=True)
    ]
    rows = []
    for idx in d.groupby(["ik_block1", "solvent"]).indices.values():
        for i, j in itertools.combinations(idx, 2):
            assert (partners[i] == j) == (partners[j] == i)
            rows.append((i, j, "mirror" if partners[i] == j else "nonmirror"))
    for idx in (
        d.loc[d.scaffold != ""]
        .groupby(["article", "solvent", "scaffold"])
        .groups.values()
    ):
        rows.extend(
            (i, j, "series")
            for i, j in itertools.combinations(idx, 2)
            if block[i] != block[j]
        )
    table = pd.DataFrame(rows, columns=["i", "j", "kind"])
    i, j = table.i.values, table.j.values
    assert (comp[i] == comp[j]).all() and (fold[i] == fold[j]).all()
    table["component"], table["fold"] = comp[i], fold[i]
    y = d.sign.to_numpy()
    table["opposite"] = (y[i] != y[j]).astype(int)
    same = table.kind.values == "mirror"
    for col, default in [("T", 23.0), ("conc", 0.5)]:
        a = d[col].fillna(default).to_numpy()
        same &= a[i] == a[j]
    checks["mirror_pairs_same_T_conc"] = same.sum()
    a, b = i[same], j[same]
    for name, err in {
        "ECFP_mirror": f.p_aug.values[a] + f.p_aug.values[b] - 1,
        "ECFP_chiral": f.p_chiral.values[a] - f.p_chiral_mirror.values[b],
    }.items():
        checks[name + "_max_matched_pair_residual"] = np.abs(err).max()
        assert np.abs(err).max() < 1e-10
    return table


def pair_features(data, i, j, same_block, reverse=False):
    """Exchangeable pair vectors. Both endpoints inverted must give the same vector."""
    pop = np.array([int(k).bit_count() for k in range(256)], np.uint8)
    fp = data["bits"][:, [0, 2, 1] if reverse else [0, 1, 2]]
    sizes = pop[fp].sum(axis=2).astype(float)

    def sim(a, b, u, v):
        common = pop[fp[a, u] & fp[b, v]].sum(axis=1)
        return common / (sizes[a, u] + sizes[b, v] - common)

    # Global descriptors contain neither R/S nor the mirror vs nonmirror label.
    g = data["glob"]
    twin = np.column_stack(
        (same_block, sim(i, j, 0, 0), g[i] + g[j], np.abs(g[i] - g[j]))
    )
    direct = 0.5 * (sim(i, j, 1, 1) + sim(i, j, 2, 2))
    crossed = 0.5 * (sim(i, j, 1, 2) + sim(i, j, 2, 1))
    idx = np.arange(len(g))
    depth = 1 - sim(idx, idx, 1, 2)
    scale = 0.5 * (depth[i] + depth[j])
    features = [
        twin,
        direct,
        crossed,
        direct - crossed,
        scale,
        (direct - crossed) / np.maximum(scale, 0.01),
    ]
    for x in data["xm" if reverse else "x"][:, :2].transpose(1, 0, 2):
        # Signed agreement for all centres and for the maximum-contrast centre.
        for tag in (
            "sum_count",
            "sum_contrast",
            "sum_pi_proximity",
            "sum_aromatic_proximity",
            "dominant_count",
            "dominant_contrast",
            "dominant_pi_proximity",
        ):
            z = x[:, FEATURES.index(tag)]
            features.append(z[i] * z[j])
        dot = np.sum(x[i] * x[j], axis=1)
        norm = np.linalg.norm(x, axis=1)
        features.append(dot / np.maximum(norm[i] * norm[j], 1e-8))
    return twin, np.round(np.column_stack(features), 8)


def relative(table, data, checks):
    i, j = table.i.values, table.j.values
    block = table.kind.to_numpy() != "series"
    fold, y = table.fold.values, table.opposite.values
    x = pair_features(data, i, j, block)
    mirror = pair_features(data, i, j, block, reverse=True)
    swapped = pair_features(data, j, i, block)
    scores = pd.DataFrame(index=table.index)
    for name, features, flipped, exchanged in zip(
        ("pair_achiral", "pair_stereo"), x, mirror, swapped, strict=True
    ):
        checks[name + "_max_swap_error"] = np.abs(features - exchanged).max()
        checks[name + "_max_inversion_error"] = np.abs(features - flipped).max()
        assert np.array_equal(features, flipped) and np.array_equal(features, exchanged)
        for k in range(5):
            te = fold == k
            # Equal total weight for same-block vs series in each training fold.
            # Do not use knowledge of mirror status to weight or stratify.
            same = block[~te].astype(int)
            w = len(same) / (2 * np.bincount(same)[same])
            model = HistGradientBoostingClassifier(
                max_iter=80,
                learning_rate=0.06,
                max_leaf_nodes=7,
                min_samples_leaf=30,
                l2_regularization=5,
                early_stopping=False,
                random_state=SEED,
            )
            model.fit(features[~te], y[~te], sample_weight=w)
            p = model.predict_proba(features[te])[:, 1]
            assert np.array_equal(p, model.predict_proba(flipped[te])[:, 1])
            scores.loc[te, name] = p
    return scores


def auc_draws(y, scores, labels):
    """Resample clusters once per draw. Count ties as half using score bins."""
    _, cluster = np.unique(labels, return_inverse=True)
    n = cluster.max() + 1
    rng = np.random.default_rng(SEED)
    counts = np.empty((DRAWS + 1, n), dtype=np.int32)
    counts[0] = 1
    for b in range(1, DRAWS + 1):
        counts[b] = np.bincount(rng.integers(n, size=n), minlength=n)
    result = {}
    for name in scores.columns:
        s = scores[name].to_numpy()
        assert np.isfinite(s).all()
        _, ids = np.unique(s, return_inverse=True)
        size = ids.max() + 1
        bins = ids + size * y
        auc = np.empty(DRAWS + 1)
        for b, freq in enumerate(counts):
            neg, pos = np.bincount(
                bins, weights=freq[cluster], minlength=2 * size
            ).reshape(2, size)
            den = neg.sum() * pos.sum()
            auc[b] = pos @ (neg.cumsum() - 0.5 * neg) / den if den else np.nan
        for b in [0, 1]:
            assert np.isclose(
                auc[b], roc_auc_score(y, s, sample_weight=counts[b, cluster])
            )
        result[name] = auc
    return pd.DataFrame(result)


def summarize(coverage, subset, y, groups, scores, primary, references):
    draws = auc_draws(y, scores, groups)
    best = draws.loc[0, references].idxmax()
    draws["best_reselected"] = draws[references].max(axis=1)
    rows = []
    for name, v in draws.items():
        delta = draws[primary] - v
        gain = v - draws["best_reselected"]
        lo, hi = np.nanquantile(v.iloc[1:], [0.025, 0.975])
        dlo, dhi = np.nanquantile(delta.iloc[1:], [0.025, 0.975])
        glo, ghi = np.nanquantile(gain.iloc[1:], [0.025, 0.975])
        rows.append(
            {
                "folds": coverage,
                "subset": subset,
                "n": len(y),
                "positives": y.sum(),
                "clusters": len(np.unique(groups)),
                "valid_boot": v.iloc[1:].count(),
                "model": name,
                "auc": v.iat[0],
                "lo": lo,
                "hi": hi,
                "primary": primary,
                "primary_minus_model": delta.iat[0],
                "delta_lo": dlo,
                "delta_hi": dhi,
                "best_reference": best,
                "model_minus_best": gain.iat[0],
                "gain_lo": glo,
                "gain_hi": ghi,
            }
        )
    print(
        coverage,
        subset,
        len(y),
        primary,
        draws[primary].iat[0],
        best,
        draws[best].iat[0],
        flush=True,
    )
    return rows


def evaluate(d, data, table, direct, paired, refs):
    absolute_rows, relative_rows = [], []
    abs_scores = pd.concat([direct, refs], axis=1)
    # Product disagreement uses only models with released probabilities. Signed
    # regression outputs from dm and cm are not probabilities.
    probs = refs.drop(columns=["dm", "cm", "dm_posthoc", "cm_posthoc"])
    p = probs.to_numpy()
    discord = 0.5 - 2 * (p[table.i] - 0.5) * (p[table.j] - 0.5)
    rel_scores = pd.concat(
        [paired, pd.DataFrame(discord, columns=probs.columns)], axis=1
    )
    for n in (5, 3):
        coverage = f"0-{n - 1}"
        ok = d.fold_article_r0.values < n
        ref_cols = refs[ok].dropna(axis=1).columns.tolist()
        subsets = {"all": ok, "single": ok & (data["counts"][:, 2] == 1)}
        for family in ["mirror", "nonmirror"]:
            endpoints = table.loc[table.kind == family, ["i", "j"]].to_numpy().ravel()
            subsets[family + "_endpoints"] = ok & np.isin(d.index, endpoints)
        for label, mask in subsets.items():
            unit_group = d.component if label.endswith("endpoints") else d.article
            absolute_rows.extend(
                summarize(
                    coverage,
                    label,
                    d.sign.to_numpy(int)[mask],
                    unit_group.to_numpy()[mask],
                    abs_scores.loc[mask, [*direct, *ref_cols]],
                    "MR",
                    ref_cols,
                )
            )
        valid = table.fold.values < n
        pair_refs = ["pair_achiral", *probs[ok].dropna(axis=1).columns]
        for family in ["nonmirror", "mirror", "series"]:
            if n == 3 and family != "nonmirror":
                continue
            mask = valid & (table.kind.values == family)
            relative_rows.extend(
                summarize(
                    coverage,
                    family,
                    table.opposite.values[mask],
                    table.component.values[mask],
                    rel_scores.loc[mask, ["pair_stereo", *pair_refs]],
                    "pair_stereo",
                    pair_refs,
                )
            )
    pd.DataFrame(absolute_rows).to_csv(OUT / "stereo_absolute.csv", index=False)
    pd.DataFrame(relative_rows).to_csv(OUT / "stereo_relative.csv", index=False)


def main():
    OUT.mkdir(exist_ok=True)
    d = units()
    data = descriptors(d)
    start = time.process_time()
    refs, f = released(d)
    d = d.reset_index(drop=True)
    mr, cip, tags = data["counts"].T
    checks = {
        "n": len(d),
        "seed": SEED,
        "bootstrap_draws": DRAWS,
        "tetrahedral_tags": tags.sum(),
        "other_atom_or_atrop_tags": 0,
        "mr_tied_centres": (tags - mr).sum(),
        "cip_non_RS_centres": (tags - cip).sum(),
        "single_mr_tied": np.count_nonzero((tags == 1) & (mr == 0)),
        "mr_descriptor_parity_max": data["err"][:, 0].max(),
        "cip_descriptor_parity_max": data["err"][:, 1].max(),
        "unsigned_descriptor_parity_max": data["err"][:, 2].max(),
        "descriptor_cpu_s": data["cpu"].sum(),
    }
    table = pairs(d, data, f, checks)
    direct = absolute(d, data, checks)
    checks["absolute_fit_cpu_s"] = time.process_time() - start
    then = time.process_time()
    paired = relative(table, data, checks)
    checks["relative_fit_cpu_s"] = time.process_time() - then
    then = time.process_time()
    evaluate(d, data, table, direct, paired, refs)
    checks["evaluation_cpu_s"] = time.process_time() - then
    pd.DataFrame([checks]).T.rename(columns={0: "value"}).to_csv(
        OUT / "stereo_checks.csv", index_label="check"
    )


if __name__ == "__main__":
    main()
