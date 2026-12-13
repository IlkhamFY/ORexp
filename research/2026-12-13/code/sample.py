"""Construct public-only article distances; lock the order before response work."""

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import rdMolDescriptors
from inputs import units, fingerprints, CACHE, OUT, SEED


def similarities(d, chiral):
    """Checkpoint 256 query rows at a time. Cache is specific to this snapshot."""
    base = CACHE / ("chiral" if chiral else "achiral")
    progress = base.with_suffix(".done")
    start = int(progress.read_text()) if progress.exists() else 0
    n = len(d)
    a = np.memmap(
        base.with_suffix(".bin"),
        mode="r+" if start else "w+",
        dtype="float32",
        shape=(n, n),
    )
    if start == n:
        return a
    fps = fingerprints(d, chiral)
    for i in range(start, n):
        a[i] = DataStructs.BulkTanimotoSimilarity(fps[i], fps)
        if (i + 1) % 256 == 0 or i == n - 1:
            a.flush()
            progress.with_suffix(".tmp").write_text(str(i + 1))
            progress.with_suffix(".tmp").replace(progress)
    return a


def descriptors(smi):
    m = Chem.MolFromSmiles(smi)
    return (
        m.GetNumHeavyAtoms(),
        rdMolDescriptors.CalcNumRotatableBonds(m),
        len(Chem.FindMolChiralCenters(m, includeUnassigned=False)),
        Chem.GetFormalCharge(m),
        sum(a.GetNumRadicalElectrons() for a in m.GetAtoms()),
        len(Chem.GetMolFrags(m)),
    )


def draw():
    d = units().query("not withheld").copy()
    sim = similarities(d, False)
    fold = d.fold_article_r0.to_numpy()
    d["sim"] = [sim[i, fold != f].max() for i, f in enumerate(fold)]
    d["fold"] = fold
    d[["heavy", "rotors", "centers", "charge", "radical", "fragments"]] = [
        descriptors(s) for s in d.smiles
    ]
    d["domain"] = (
        (d.heavy <= 30)
        & (d.rotors <= 6)
        & (d.charge == 0)
        & (d.radical == 0)
        & (d.fragments == 1)
    )
    d["sim_bin"] = np.searchsorted(np.float32([0.4, 0.55]), d.sim, side="right")
    d["mag_bin"] = np.searchsorted([10, 50], d.value.abs(), side="right")
    d.to_parquet(CACHE / "cohort.parquet")
    eligible = d[d.domain & (d.fold < 3)]
    rng = np.random.default_rng(SEED)
    groups = [
        rng.permutation(g.index) for _, g in eligible.groupby(["sim_bin", "mag_bin"])
    ]
    assert len(groups) == 9 and min(map(len, groups)) >= 34
    order = [gs[i] for i in range(34) for gs in groups][:300]
    sample = d.loc[order].rename_axis("idx").reset_index()
    sample.insert(0, "order", range(1, len(order) + 1))
    assert sample.idx.is_unique
    keep = [
        "order",
        "idx",
        "article",
        "fold",
        "sim_bin",
        "mag_bin",
        "rotors",
        "heavy",
        "sim",
    ]
    sample[keep].to_csv(OUT / "sample.csv", index=False)
    sample[keep + ["smiles", "solvent", "T"]].to_csv(CACHE / "sample.csv", index=False)
    d.assign(selected=d.index.isin(order)).groupby(["fold", "sim_bin", "mag_bin"]).agg(
        n=("sign", "size"), eligible=("domain", "sum"), selected=("selected", "sum")
    ).to_csv(OUT / "sampling.csv")
    print(
        len(d),
        d.domain.sum(),
        len(eligible),
        sample.article.nunique(),
        sample.solvent.value_counts(),
    )


if __name__ == "__main__":
    draw()
