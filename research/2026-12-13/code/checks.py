"""Reconcile population and metric definitions, including non-D vs unknown wavelengths."""

from itertools import combinations
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from inputs import DATA, PRED, CACHE, OUT, units


def compare():
    # [FROM PROJECT RECORDS] Appendix D point estimates, not published predictions.
    reference = {
        "random": {
            "achiral": (0.835, 0.235, 0.276),
            "chiral": (0.864, 0.619, 0.275),
            "mirror": (0.858, 0.927, 0.277),
            "knn": (0.858, 0.567, 0.276),
            "dm": (0.833, 0.549, 0.287),
            "3D": (0.857, 0.734, 0.300),
        },
        "scaffold": {
            "achiral": (0.758, 0.506, 0.317),
            "chiral": (0.781, 0.638, 0.315),
            "mirror": (0.769, 0.766, 0.317),
            "knn": (0.773, 0.587, 0.327),
            "dm": (0.744, 0.573, 0.323),
            "3D": (0.773, 0.700, 0.330),
        },
        "enantiomer": {
            "achiral": (0.850, 0.516, 0.277),
            "chiral": (0.873, 0.743, 0.276),
            "mirror": (0.858, 0.869, 0.279),
            "knn": (0.868, 0.710, 0.275),
            "dm": (0.841, 0.657, 0.285),
            "3D": (0.863, 0.762, 0.294),
            "cm": (0.851, 0.662, 0.278),
            "anti": (0.738, 0.727, 0.290),
            "antiCIP": (0.849, 0.819, 0.292),
            "3Danti": (0.866, 0.843, 0.301),
            "dmaug": (0.523, 0.538, np.nan),
        },
        "article": {
            "achiral": (0.539, 0.501, 0.376),
            "chiral": (0.568, 0.536, 0.376),
            "mirror": (0.615, 0.635, 0.373),
            "knn": (0.557, 0.543, 0.417),
            "dm": (0.514, 0.488, 0.379),
            "3D": (0.521, 0.500, 0.379),
            "cm": (0.533, 0.498, 0.378),
            "anti": (0.500, 0.474, 0.373),
            "antiCIP": (0.540, 0.604, 0.377),
            "3Danti": (0.578, 0.623, 0.390),
        },
        "time": {
            "achiral": (0.537, 0.485, 0.384),
            "chiral": (0.549, 0.541, 0.381),
            "mirror": (0.582, 0.610, 0.378),
            "knn": (0.519, 0.541, 0.429),
        },
    }
    out = []
    raw = pd.read_csv(OUT / "instances.csv")
    for (s, m), g in raw.groupby(["split", "model"]):
        rec = reference[s][m]
        item = dict(
            split=s,
            model=m,
            n_instances=len(g),
            public_test_rows=g.n_test.sum(),
            withheld_test_rows=g.n_skipped_withheld.sum(),
        )
        for col, val in zip(["sign_auroc", "pair_auroc", "logabs_mae"], rec):
            item[col + "_record"] = val
            item[col + "_public"] = g[col].mean()
            item[col + "_difference"] = g[col].mean() - val
        out.append(item)
    pd.DataFrame(out).to_csv(OUT / "record_comparison.csv", index=False)


def provenance():
    d = units()
    t = pd.read_parquet(CACHE / "unit_table.parquet")
    fp = pd.read_parquet(PRED / "preds_fp_all.parquet")
    raw = pd.concat(
        [
            pd.read_parquet(DATA / "data" / f"orexp_{s}.parquet")
            for s in ["commercial", "non_commercial"]
        ]
    )
    mapping = pd.read_parquet(DATA / "data/orexp_benchmark_unit_records.parquet")
    mapping["ik_block1"] = mapping.inchikey.str[:14]
    cases = []
    for k in range(5):
        f = fp[(fp.split == "random") & (fp.seed == k)].set_index("idx")
        test = f.index.intersection(d.index[~d.withheld])
        mates = t.mirror_idx.loc[test]
        for i, j in mates[mates.isin(d.index[~d.withheld]) & ~mates.isin(test)].items():
            cases.append(
                [
                    k,
                    i,
                    j,
                    d.at[i, "article"],
                    d.at[j, "article"],
                    d.at[i, "value"],
                    d.at[j, "value"],
                    f.at[i, "p_sign_achiral"],
                ]
            )
    pd.DataFrame(
        cases,
        columns=[
            "seed",
            "test",
            "train",
            "test_pmcid",
            "train_pmcid",
            "value",
            "partner_value",
            "score",
        ],
    ).to_csv(OUT / "random_partner.csv", index=False)
    a = raw[raw.tier == "A"].copy()
    a["solvent"] = a.solvent.fillna("unknown")
    measured = a.wavelength_nm.notna()
    sodium = a[a.wavelength_nm == 589]
    other = a[measured & (a.wavelength_nm != 589)]
    keys = ["inchikey", "solvent"]
    repeats = (
        sodium.groupby(keys)
        .value_deg.agg(["min", "max", "size", "median"])
        .query("size>=2")
    )
    clashes = repeats["min"] * repeats["max"] < 0
    small = repeats["median"].abs() < 10
    replicated = sodium.merge(repeats.reset_index(), on=keys)
    deviations = (replicated.value_deg - replicated["median"]).abs()
    mad = deviations.groupby([replicated[c] for c in keys]).median()
    replicated[replicated["min"] * replicated["max"] < 0][
        ["record_id", "pmcid", "value_deg", "solvent", "inchikey"]
    ].to_csv("audit/replicate_opposition.csv", index=False)
    c = sodium[
        (sodium.solvent == "chloroform")
        & sodium.concentration_unit.str.startswith("g/")
    ].dropna(subset="concentration")
    multi = (
        d[~d.withheld]
        .pivot(index="inchikey", columns="solvent", values="value")
        .dropna(thresh=2)
    )
    overlap = multi[["chloroform", "methanol"]].dropna()

    def pairs(u, col):
        links = [
            p
            for v in u.groupby("ik_block1")[col].unique()
            for p in combinations(sorted(v), 2)
        ]
        return len(links), len(set(links))

    results = dict(
        known_non_D=len(other),
        unknown_wavelength=(~measured).sum(),
        sodium=len(sodium),
        multi_known_wavelength=(a.groupby(keys).wavelength_nm.nunique() > 1).sum(),
        D_and_other=len(
            set(zip(sodium.inchikey, sodium.solvent))
            & set(zip(other.inchikey, other.solvent))
        ),
        ee=a.ee_context.notna().mean(),
        missing_T=a.temperature_C.isna().mean(),
        room_T=a.temperature_C.between(20, 25).mean(),
        repeat_groups=len(repeats),
        median_group_MAD=mad.median(),
        opposed=clashes.sum(),
        repeat_median_range=(repeats["max"] - repeats["min"]).median(),
        small_groups=small.sum(),
        small_opposed=(small & clashes).sum(),
        n_conc=len(c),
        rho_conc=spearmanr(c.concentration, c.value_deg.abs()).statistic,
        multi_solvent=len(multi),
        solvent_conflicts=(np.sign(multi).nunique(axis=1) > 1).sum(),
        chloroform_methanol=len(overlap),
        agreement=(overlap.prod(axis=1) > 0).sum(),
        pearson=overlap.corr().iloc[0, 1],
        median_delta=(overlap.chloroform - overlap.methanol).abs().median(),
    )
    for name, df, col in [("unit", d, "article"), ("record", mapping, "pmcid")]:
        for group, sub in [("public", df[~df.withheld]), ("total", df)]:
            n, distinct = pairs(sub, col)
            results[name + "_" + group + "_links"] = n
            results[name + "_" + group + "_pairs"] = distinct
    for name, ix in [
        ("non_D", measured & (a.wavelength_nm != 589)),
        ("unknown", ~measured),
    ]:
        a[ix].sort_values("record_id").iloc[:5][
            ["pmcid", "record_id", "value_deg", "wavelength_nm"]
        ].to_csv(f"audit/{name}_examples.csv", index=False)
    pd.Series(results).to_csv(OUT / "conditions.csv", header=["value"])


if __name__ == "__main__":
    compare()
    provenance()
