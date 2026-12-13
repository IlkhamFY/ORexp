"""Compare two completed H3 arrays locally after QC, never on disjoint success sets."""

from pathlib import Path
import argparse
import pandas as pd
from inputs import CACHE, OUT
from stats_or import Bootstrap, ci


def contrast(base, arm):
    ids = pd.read_csv(OUT / "sample.csv").set_index("idx")
    y = pd.read_parquet(CACHE / "cohort.parquet").sign.loc[ids.index]
    for name, folder in [("base", base), ("arm", arm)]:
        u = pd.read_csv(folder / "h3_units.csv").set_index("idx")
        assert ids.index.equals(u.index) and ids.order.equals(u.order)
        ids[name] = u.alpha.where(u.status == "ok")
    print(pd.crosstab(ids.base.notna(), ids.arm.notna()))
    ok = ids.dropna(subset=["base", "arm"])
    if len(ok) < 150:
        raise ValueError("not enough paired successes")
    for label, g in [
        ("all", ok),
        ("rigid", ok[ok.rotors <= 1]),
        ("flexible", ok[ok.rotors > 1]),
    ]:
        if not len(g):
            continue
        b = Bootstrap(g.article)
        old = g.base.gt(0)
        new = g.arm.gt(0)
        gain = b.mean(new.eq(y.loc[g.index])) - b.mean(old.eq(y.loc[g.index]))
        stats = ci(gain, "delta")
        print(label, len(g), stats, ci(b.mean(new != old), "flip"))
        if label == "all":
            print(
                "KEEP"
                if gain[0] >= 0.05 and stats["delta_lo"] > 0
                else "KILL"
                if stats["delta_hi"] < 0.05
                else "WEAK"
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("base", type=Path)
    p.add_argument("arm", type=Path)
    args = p.parse_args()
    contrast(args.base, args.arm)
