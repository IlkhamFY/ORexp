"""Record-level corrections applied in release v0.2.
Usage: python scripts/release_fixes.py in.parquet out.parquet"""
import sys
import pandas as pd

DUPLICATE_OF = {
    "OR61c087752118": "OR1f675a4c8d23",
    "OR1961c50e293e": "ORa3207416cdde",
    "OR98783cdf1a9a": "OR83b1474d61c1",
    "OR54122f301f25": "ORd5e5cb0d4675",
}
UNMARKED_LITERATURE = ["OR4c4055e046e1"]
MG_PER_ML_ARTICLES = ["PMC3915196"]  # unit stated in the article's general methods


def add_flag(d, rid, tok):
    m = d.record_id == rid
    if m.any():
        old = d.loc[m, "flag"].fillna("").iloc[0]
        d.loc[m, "flag"] = f"{old};{tok}" if old else tok


def apply(d):
    d = d.copy()
    for rid, keep in DUPLICATE_OF.items():
        add_flag(d, rid, f"duplicate_of:{keep}")
    for rid in UNMARKED_LITERATURE:
        add_flag(d, rid, "unmarked_literature_value")
    m = d.pmcid.isin(MG_PER_ML_ARTICLES) & (d.concentration_unit == "g/100 mL (assumed)")
    d.loc[m, "concentration_unit"] = "mg/mL"
    return d


if __name__ == "__main__":
    apply(pd.read_parquet(sys.argv[1])).to_parquet(sys.argv[2], index=False)
