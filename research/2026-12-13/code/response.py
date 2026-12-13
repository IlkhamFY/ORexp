"""H3 matched scoring. H4 runs only on an eligible non-KILL decision."""

import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logit
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from inputs import CACHE, OUT, SEED
from stats_or import Bootstrap, ci


def grouped(y, g, n):
    split = StratifiedGroupKFold(n, shuffle=True, random_state=SEED)
    for tr, te in split.split(np.zeros(len(y)), y, groups=g):
        assert not set(g[tr]).intersection(g[te])
        yield tr, te


def stacked(d):
    # Within an original fold, base-model scores for all rows come from
    # one model which saw none of their measured labels.
    def predict(x, y, tr, te, c):
        model = make_pipeline(
            StandardScaler(), LogisticRegression(C=c, max_iter=500, random_state=SEED)
        )
        return model.fit(x[tr], y[tr]).predict_proba(x[te])[:, 1]

    predictions = []
    for fold, v in d.groupby("fold"):
        x = np.column_stack(
            [
                np.sign(v.alpha),
                np.sign(v.alpha) * np.log10(1 + abs(v.alpha)),
                logit(v.mirror.clip(1e-6, 1 - 1e-6)),
                v.rotors,
            ]
        )
        y = v.sign.values
        g = v.component.values
        for k, (tr, te) in enumerate(grouped(y, g, 5)):
            cv = list(grouped(y[tr], g[tr], 3))

            def quality(c):
                pred = np.zeros(len(tr))
                for a, b in cv:
                    pred[b] = predict(x, y, tr[a], tr[b], c)
                return roc_auc_score(y[tr], pred)

            c = max([0.1, 1.0, 10.0], key=quality)
            predictions.append(
                pd.DataFrame(
                    dict(
                        idx=v.index[te],
                        source_fold=fold,
                        outer=k,
                        C=c,
                        probability=predict(x, y, tr, te, c),
                    )
                )
            )
    return pd.concat(predictions).set_index("idx").loc[d.index]


def decision(accuracy, advantage):
    a = ci(accuracy)
    v = ci(advantage)
    if (
        a["auc"] >= 0.65
        and a["auc_lo"] >= 0.58
        and v["auc"] >= 0.08
        and v["auc_lo"] > 0
    ):
        return "KEEP"
    if (a["auc_lo"] <= 0.55 <= a["auc_hi"] and v["auc_lo"] <= 0 <= v["auc_hi"]) or v[
        "auc_hi"
    ] <= 0:
        return "KILL"
    return "WEAK"


def score(folder):
    if folder == OUT:
        gate = json.loads((folder / "h3_gate.json").read_text())
        assert gate["passed"] and gate["matches"] >= 3
    manifest = pd.read_csv(OUT / "sample.csv").set_index("idx")
    units = pd.read_csv(folder / "h3_units.csv").set_index("idx")
    assert len(units) == 300 and units.index.equals(manifest.index)
    assert np.array_equal(units.order, manifest.order)
    d = pd.read_parquet(CACHE / "cohort.parquet").loc[manifest.index]
    assert (manifest.article == d.article).all() and (manifest.fold == d.fold).all()
    preds = pd.read_parquet(CACHE / "scores.parquet")
    d = (
        d.join(units)
        .join(preds)
        .join(pd.read_parquet(CACHE / "alignment.parquet")[["oriented"]])
    )
    d = d[d.status == "ok"].copy()
    assert np.isfinite(d[["alpha", "oriented", *preds.columns]].values).all()
    masks = {
        "all": d.fold >= 0,
        "rigid": d.rotors <= 1,
        "flexible": d.rotors >= 2,
        "large_response": d.alpha.abs() >= 50,
        "near_zero": d.alpha.abs() < 10,
        "flip": d.flip.eq(1),
        "no_flip": d.flip.eq(0),
        "dominant": d.max_weight >= 0.9,
        "multiple": d.n_conf >= 2,
        "one": d.n_conf == 1,
        "cancellation": d.cancellation >= 0.5,
        "weak_cancellation": d.cancellation < 0.5,
        "ALPB": d.alpb != "gas",
    }
    for col in ("sim_bin", "mag_bin", "fold", "solvent"):
        for value, n in d[col].value_counts().items():
            if n >= 10:
                masks[f"{col}_{value}"] = d[col].eq(value)
    rows = []
    for key, mask in masks.items():
        v = d[mask]
        if len(v) < 2:
            continue
        b = Bootstrap(v.article)
        accs, aucs = {}, {}
        for m in [*preds.columns, "oriented", "alpha_minimum", "alpha"]:
            cutoff = 0 if m in ("cm", "dm", "alpha", "alpha_minimum") else 0.5
            accs[m] = b.mean((v[m] > cutoff).eq(v.sign))
            aucs[m] = b.auc(v.sign, v[m])
        best = np.max([accs[m] for m in preds], axis=0)
        best_auc = np.max([aucs[m] for m in preds], axis=0)
        for m in accs:
            rows.append(
                dict(
                    subset=key,
                    method=m,
                    n=len(v),
                    articles=v.article.nunique(),
                    positive=v.sign.sum(),
                    correct=round(accs[m][0] * len(v)),
                    **ci(accs[m], "accuracy"),
                    **ci(aucs[m]),
                    **ci(accs[m] - best, "vs_best"),
                    **ci(aucs[m] - best_auc, "auc_vs_best"),
                    **ci(accs[m] - accs["alpha"], "vs_ensemble"),
                )
            )
        if key == "all":
            verdict = (
                decision(accs["alpha"], accs["alpha"] - best)
                if len(d) >= 150
                else "pilot"
            )
            rho = spearmanr(v.value, v.alpha).statistic
            rho_b = [
                spearmanr(
                    np.repeat(v.value.values, w[b.group]),
                    np.repeat(v.alpha.values, w[b.group]),
                ).statistic
                for w in b.w[1:]
            ]
            summary = dict(
                verdict=verdict,
                attempted=len(units),
                n=len(v),
                articles=v.article.nunique(),
                **ci(np.r_[rho, rho_b], "spearman"),
                strongest=max(preds.columns, key=lambda m: accs[m][0]),
                **ci(accs["alpha"], "accuracy"),
                **ci(accs["alpha"] - best, "gain"),
                **ci(aucs["alpha"]),
                **ci(aucs["alpha"] - best_auc, "auc_gain"),
            )
            # Optional population sensitivity under random sampling within cells.
            cells = (
                pd.read_csv(OUT / "sampling.csv")
                .query("fold<3")
                .groupby(["sim_bin", "mag_bin"])
                .eligible.sum()
            )
            freq = v.groupby(["sim_bin", "mag_bin"]).size()
            weights = (
                (cells / freq)
                .reindex(pd.MultiIndex.from_frame(v[["sim_bin", "mag_bin"]]))
                .values
            )
            summary["cell_weighted_accuracy"] = np.average(
                (v.alpha > 0) == v.sign, weights=weights
            )
    pd.DataFrame(rows).to_csv(folder / "physics_metrics.csv", index=False)
    if verdict in ("WEAK", "KEEP"):
        h = stacked(d)
        h.to_csv(folder / "hybrid_oof.csv")
        b = Bootstrap(d.article)
        mix = b.auc(d.sign, h.probability)
        deltas = [mix - b.auc(d.sign, d[x]) for x in ["alpha", "mirror"]]
        keep = all(v[0] >= 0.05 and ci(v)["auc_lo"] > 0 for v in deltas)
        kill = all(v[0] <= 0 for v in deltas)
        summary.update(
            hybrid="KEEP" if keep else "KILL" if kill else "WEAK",
            **ci(mix, "hybrid_auc"),
            **ci(deltas[0], "over_physics"),
            **ci(deltas[1], "over_mirror"),
        )
    print(summary)
    (folder / "response.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--folder", type=Path, default=OUT)
    score(p.parse_args().folder)
