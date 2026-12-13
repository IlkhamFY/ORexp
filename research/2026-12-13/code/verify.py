"""Independent numerical and release-boundary checks for the generated tables."""

from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
import pymupdf
from PIL import Image
from sklearn.metrics import roc_auc_score
from inputs import CACHE, OUT, units, DATA, SEED
from stats_or import Bootstrap


def bootstrap_check():
    rng = np.random.default_rng(SEED)
    y = rng.integers(2, size=170)
    scores = rng.integers(5, size=len(y))
    mask = rng.random(len(y)) > 0.35
    boot = Bootstrap(rng.integers(19, size=len(y)), draws=100)
    vals = boot.auc(y, scores, mask)
    for a, w in zip(vals, boot.w, strict=True):
        assert (
            abs(
                a
                - roc_auc_score(
                    y[mask], scores[mask], sample_weight=w[boot.group[mask]]
                )
            )
            < 1e-12
        )


def numeric():
    d = units()
    sub = d[~d.withheld]
    t = pd.read_parquet(CACHE / "unit_table.parquet")
    p = pd.read_parquet(CACHE / "scores.parquet")
    assert sub.index.equals(p.index)
    assert np.array_equal(sub.sign, sub.value > 0)
    assert np.allclose(sub.logabs, np.log10(1 + sub.value.abs()))
    for k in range(5):
        assert d.groupby("component")[f"fold_article_r{k}"].nunique().max() == 1
    support = pd.read_csv(OUT / "support.csv")
    far = pd.read_parquet(CACHE / "support.parquet").all_sim < 0.4
    for model in p:
        if model in ("knn", "cm", "anti", "antiCIP"):
            continue
        use = far & p[model].notna()
        ref = support[
            (support.stratum == "strict<.4") & (support.model == model)
        ].auc.item()
        assert np.isclose(ref, roc_auc_score(sub.sign[use], p.loc[use, model]))
    validation = pd.read_csv(OUT / "validation.csv")
    for r in range(5):
        key = f"article_r{r}"
        scores = pd.read_parquet(CACHE / f"validation_{key}.parquet").loc[sub.index]
        for model in scores:
            for task in ("all", "pair"):
                ix = (
                    t.mirror_idx.loc[sub.index].isin(sub.index)
                    if task == "pair"
                    else sub.logabs.notna()
                )
                name = "mirror_mean" if model == "mirror" else model
                z = validation[
                    (validation.split == key)
                    & (validation.model == name)
                    & (validation.endpoint == task)
                ]
                assert z.n.item() == ix.sum()
                assert (
                    abs(
                        z.auc.item()
                        - roc_auc_score(sub.sign[ix], scores.loc[ix, model])
                    )
                    < 1e-10
                )
    cases = pd.read_csv("audit/confident.csv")
    assert cases.groupby("model").size().eq(50).all()
    assert np.all(np.abs((cases.unit_value > 0).astype(int) - cases.score) > 0.5)
    records = pd.read_parquet(
        DATA / "data/orexp_benchmark_unit_records.parquet"
    ).set_index("record_id")
    for row in cases.itertuples():
        rec = records.loc[row.record_id]
        assert rec.pmcid == row.pmcid and rec.inchikey == sub.at[row.idx, "inchikey"]
        assert abs(rec.value_deg - row.printed_value) < 1e-8
    for filename in Path("audit").glob("*.csv"):
        audit = pd.read_csv(filename)
        assert not {"snippet", "compound_name"}.intersection(audit.columns)
        if "snippet_verbatim" in audit:
            # This release column records availability, not the text itself.
            assert audit.snippet_verbatim.dtype == bool
    h = json.loads((OUT / "h3_gate.json").read_text())
    assert (
        h["passed"]
        and h["config"]["sample_sha256"]
        == hashlib.sha256((CACHE / "sample.csv").read_bytes()).hexdigest()
    )
    resp = pd.read_csv(OUT / "h3_units.csv").set_index("idx")
    assert resp.index.equals(pd.read_csv(OUT / "sample.csv").set_index("idx").index)
    v = resp[resp.status.eq("ok")]
    truth = sub.sign.loc[v.index]
    r = json.loads((OUT / "response.json").read_text())
    assert r["n"] == len(v)
    assert abs(r["accuracy"] - truth.eq(v.alpha > 0).mean()) < 1e-10
    assert abs(r["auc"] - roc_auc_score(truth, v.alpha)) < 1e-10
    best = max(
        truth.eq(p.loc[v.index, m] > (0 if m in ("cm", "dm") else 0.5)).mean()
        for m in p
    )
    assert abs(r["gain"] - (r["accuracy"] - best)) < 1e-10


def figures():
    for f in ("transfer", "ranking", "cases"):
        with Image.open(f"figures/{f}.png") as image:
            assert image.width == 2100 and abs(image.info["dpi"][0] - 300) < 0.1
        with pymupdf.open(f"figures/{f}.pdf") as doc:
            assert len(doc) == 1 and abs(doc[0].rect.width - 504) < 0.1


if __name__ == "__main__":
    bootstrap_check()
    numeric()
    figures()
    print(
        "[VERIFIED] Weighted ranks, split checks, score joins, AI audit provenance, physics contrasts and figure dimensions passed."
    )
