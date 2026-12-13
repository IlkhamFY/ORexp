"""Exact weighted Mann-Whitney statistic; share cluster draws across contrasts."""

import numpy as np
import pandas as pd
from inputs import SEED


class Bootstrap:
    def __init__(self, groups, draws=2000, seed=SEED):
        self.group, ids = pd.factorize(np.asarray(groups), sort=True)
        assert min(self.group) >= 0
        n = len(ids)
        rng = np.random.default_rng(seed)
        self.w = np.ones((draws + 1, n), dtype=np.int32)
        for i in range(1, draws + 1):
            self.w[i] = np.bincount(rng.integers(n, size=n), minlength=n)

    def auc(self, y, score, mask=None):
        y, score = np.asarray(y), np.asarray(score)
        take = np.flatnonzero(np.isfinite(score) & np.isfinite(y))
        if mask is not None:
            take = take[np.asarray(mask)[take]]
        if not len(take) or len(np.unique(y[take])) < 2:
            return np.full(len(self.w), np.nan)
        i = take[score[take].argsort(kind="stable")]
        g = self.group[i]
        starts = np.r_[0, np.flatnonzero(np.diff(score[i])) + 1]
        pos = y[i].astype(np.int32)
        neg = 1 - pos
        result = []
        for batch in np.array_split(self.w, 32):
            w = batch[:, g]
            a = np.add.reduceat(w * pos, starts, axis=1, dtype=np.float64)
            b = np.add.reduceat(w * neg, starts, axis=1, dtype=np.float64)
            denom = a.sum(1) * b.sum(1)
            with np.errstate(invalid="ignore"):
                result.append((a * (b.cumsum(1) - b * 0.5)).sum(1) / denom)
        return np.concatenate(result)

    def mean(self, x):
        x = np.asarray(x, float)
        ok = np.isfinite(x)
        num = np.bincount(self.group[ok], weights=x[ok], minlength=self.w.shape[1])
        den = np.bincount(self.group[ok], minlength=self.w.shape[1])
        with np.errstate(invalid="ignore"):
            return (self.w @ num) / (self.w @ den)


def ci(a, name="auc"):
    finite = a[1:][np.isfinite(a[1:])]
    lo, hi = np.quantile(finite, [0.025, 0.975]) if len(finite) else (np.nan, np.nan)
    return {
        name: a[0],
        name + "_lo": lo,
        name + "_hi": hi,
        name + "_draws": len(finite),
    }
