"""H8: explicit exterior features of a stereo center, summed over sites."""

import itertools
from collections import Counter
import zlib
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import normalize
from rdkit import Chem
from inputs import CACHE, OUT, SEED, common
from stats_or import Bootstrap, ci


def token(a):
    return (
        a.GetAtomicNum(),
        a.GetDegree(),
        a.GetTotalNumHs(),
        a.GetFormalCharge(),
        int(a.GetIsAromatic()),
        int(a.GetHybridization()),
    )


def branch(a, parent, r):
    # Nonbacktracking walks give invariant labels also on rings.
    if r == 0:
        return token(a)
    neighbors = []
    for b in a.GetBonds():
        x = b.GetOtherAtom(a)
        if x.GetIdx() != parent:
            neighbors.append((b.GetBondTypeAsDouble(), branch(x, a.GetIdx(), r - 1)))
    return token(a), tuple(sorted(neighbors))


def ligand(a, center):
    if a is None or a.GetAtomicNum() == 1:
        return (1,)
    return (
        a.GetAtomicNum(),
        *(
            1000 + zlib.crc32(repr((r, branch(a, center, r))).encode())
            for r in range(3)
        ),
    )


def exterior(smi):
    """Expand det(v1,v2,v3,v4) by multilinearity in the ordered indicator basis."""
    m = Chem.MolFromSmiles(smi)
    vec = Counter()
    for c in m.GetAtoms():
        if c.GetChiralTag() not in (
            Chem.ChiralType.CHI_TETRAHEDRAL_CW,
            Chem.ChiralType.CHI_TETRAHEDRAL_CCW,
        ):
            continue
        neighbors = list(c.GetNeighbors())
        if len(neighbors) == 3 and c.GetTotalNumHs() == 1:
            neighbors.append(None)  # RDKit's virtual H is last in neighbor order.
        if len(neighbors) != 4:
            continue
        orient = 1 if c.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CW else -1
        lig = [ligand(x, c.GetIdx()) for x in neighbors]
        for idx in itertools.product(*lig):
            if len(set(idx)) != 4:
                continue
            inversions = sum(i > j for i, j in itertools.combinations(idx, 2))
            vec[(c.GetAtomicNum(), *sorted(idx))] += orient * (-1) ** inversions
    return {k: v for k, v in vec.items() if v}


def features(d):
    vocab = {}
    ids, values, indptr = [], [], [0]
    rng = np.random.default_rng(SEED)
    check = set(rng.choice(len(d), 300, replace=False))
    for j, s in enumerate(d.smiles):
        v = exterior(s)
        if j in check:
            assert exterior(common.mirror_smiles(s)) == {k: -x for k, x in v.items()}
        for k, x in v.items():
            ids.append(vocab.setdefault(k, len(vocab)))
            values.append(x)
        indptr.append(len(ids))
    x = sparse.csr_matrix(
        (np.array(values, float), ids, indptr), shape=(len(d), len(vocab))
    )
    return normalize(x)


def main():
    d = pd.read_parquet(CACHE / "cohort.parquet").join(
        pd.read_parquet(CACHE / "support.parquet")
    )
    x = features(d)
    score = pd.read_parquet(CACHE / "scores.parquet").loc[d.index, ["mirror"]].copy()
    for k in range(5):
        test = d.fold.to_numpy() == k
        for name, featureset in [("oriented", x), ("absolute", abs(x))]:
            fit = LogisticRegression(
                C=1.0,
                fit_intercept=False,
                solver="liblinear",
                max_iter=500,
                random_state=SEED,
            )
            fit.fit(featureset[~test], d.sign[~test])
            assert fit.n_iter_.max() < 500
            score.loc[test, name] = fit.predict_proba(featureset[test])[:, 1]
    score.to_parquet(CACHE / "alignment.parquet")
    rows = []
    for key, ix in {
        "all": d.fold >= 0,
        "strict<.4": d.all_sim < 0.4,
        "one": d.centers.eq(1),
    }.items():
        b = Bootstrap(d.article[ix])
        ref = b.auc(d.sign[ix], score.mirror[ix])
        for col in score.columns:
            a = ref if col == "mirror" else b.auc(d.sign[ix], score[col][ix])
            rows.append(
                dict(
                    subset=key,
                    model=col,
                    n=ix.sum(),
                    articles=d.article[ix].nunique(),
                    vocabulary=x.shape[1],
                    zero_vectors=(np.diff(x.indptr)[ix] == 0).sum(),
                    mirror_checks=300,
                    **ci(a),
                    **ci(a - ref, "gain"),
                )
            )
    pd.DataFrame(rows).to_csv(OUT / "alignment.csv", index=False)


if __name__ == "__main__":
    main()
