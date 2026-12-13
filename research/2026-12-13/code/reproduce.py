"""Evaluate published predictions with upstream score_instance, including partner policy."""

import numpy as np
import pandas as pd
from scipy.special import expit
from sklearn.metrics import roc_auc_score
from inputs import units, PRED, CACHE, OUT, common
import evaluate_orexp as ev


def predictions():
    # Explicit map to avoid folding sensitivity, smoke or augmentation-only runs together.
    for source, schema in {
        "fp_all": {
            "achiral": ("p_sign_achiral", "logabs_pred_achiral"),
            "chiral": ("p_sign", "logabs_pred"),
            "mirror": ("p_sign_aug", "logabs_pred_aug"),
        },
        "extra_lgbm": {
            "achiral": ("p_achiral", "q_achiral"),
            "chiral": ("p_chiral", "q_chiral"),
            "mirror": ("p_aug", "q_aug"),
            "knn": ("p_knn", "q_knn"),
        },
        "extra_knn": {"knn": ("p_knn", "q_knn")},
    }.items():
        raw = pd.read_parquet(PRED / f"preds_{source}.parquet")
        for name, (p, q) in schema.items():
            for (s, k, f), g in raw.groupby(
                ["split", "seed", raw.get("fold", raw.seed)]
            ):
                part = g[["idx", p, q]].rename(columns={p: "score", q: "logabs_pred"})
                if p + "_mirror" in g:
                    part["score_mirror"] = g[p + "_mirror"]
                yield s, int(k if s == "time" else f), name, part, 0.5

    for family, variants in {
        "chemprop": {"dm": "dm", "dmaug": "dmaug", "cm": "cm"},
        "anti": {
            "anti": "anti",
            "antiart": "anti",
            "anticip": "antiCIP",
            "anticipart": "antiCIP",
        },
        "chiro": {"ch": "3D", "chart": "3D", "chanti": "3Danti", "chartanti": "3Danti"},
    }.items():
        for tag, model in variants.items():
            for file in sorted(PRED.glob(f"preds_{family}_{tag}_*.parquet")):
                g = pd.read_parquet(file)
                s, k = g.split.unique().item(), int(g.seed.unique().item())
                part = g[["idx", "logabs_pred"]].copy()
                signed = "signed_pred" in g
                part["score"] = g.signed_pred if signed else g.p_sign
                part["score_mirror"] = (
                    g.signed_pred_mirror
                    if signed
                    else expit(g.logit_mirror)
                    if "logit_mirror" in g
                    else g.p_sign_mirror
                )
                yield s, k, model, part, 0 if signed else 0.5


def main():
    d = units()
    common.UNITS = PRED.parent / "data/orexp_benchmark_units.parquet"
    t = ev.unit_table()
    t.to_parquet(CACHE / "unit_table.parquet")
    dpairs = ev.diastereomer_pairs(t)
    rows, scores, exclusions = [], {}, []
    for s, fold, model, part, thr in predictions():
        raw = part.idx.to_numpy()
        goal = np.flatnonzero(common.split_mask(d, s, fold))
        assert np.array_equal(np.sort(raw), goal), (s, fold, model)
        assert np.isfinite(part.score).all()
        r = ev.score_instance(t, part, thr, dpairs)
        sub = part[~d.withheld.to_numpy()[raw]].set_index("idx")
        both = sub[t.mirror_idx.loc[sub.index].isin(sub.index)]
        r["both_in_test"] = len(both)
        r["both_auc"] = roc_auc_score(t.sign.loc[both.index], both.score)
        split = "article" if s.startswith("article") else s
        rep = int(s[-1]) if "_r" in s else 0
        rows.append(dict(split=split, repeat=rep, fold=fold, model=model, **r))
        if split == "article" and rep == 0:
            scores.setdefault(model, []).append(sub.score)
        if model == "chiral":
            for idx in raw[d.withheld.to_numpy()[raw]][:3]:
                exclusions.append(
                    [
                        s,
                        fold,
                        idx,
                        d.at[idx, "article"],
                        d.at[idx, "inchikey"],
                        part.loc[part.idx == idx, "score"].item(),
                        "withheld",
                    ]
                )
    metrics = pd.DataFrame(rows).sort_values(["split", "model", "repeat", "fold"])
    assert not metrics.duplicated(["split", "model", "repeat", "fold"]).any()
    metrics.to_csv(OUT / "instances.csv", index=False)
    cols = [
        "n_test",
        "n_skipped_withheld",
        "sign_auroc",
        "n_enantiomer_pair_units",
        "pair_auroc",
        "logabs_mae",
        "both_in_test",
        "both_auc",
        "diastereomer_concordance",
    ]
    summary = metrics.groupby(["split", "model"])[cols].agg(["mean", "std"])
    summary.columns = ["_".join(c) for c in summary.columns]
    summary.insert(0, "instances", metrics.groupby(["split", "model"]).size())
    summary.to_csv(OUT / "models.csv")
    print(summary.iloc[:, [0, 5, 9, 11, 15]].round(4).to_string())
    scores = pd.DataFrame(
        {k: pd.concat(v, verify_integrity=True) for k, v in scores.items()}
    )
    assert set(scores.index) == set(d.index[~d.withheld])
    scores.sort_index().to_parquet(CACHE / "scores.parquet")
    pd.DataFrame(
        exclusions,
        columns=[
            "split",
            "fold",
            "idx",
            "pmcid",
            "inchikey",
            "chiral_score",
            "value_status",
        ],
    ).to_csv(OUT / "exclusions.csv", index=False)


if __name__ == "__main__":
    main()
