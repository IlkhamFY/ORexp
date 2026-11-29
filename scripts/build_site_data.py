"""Prepare the explorer's data from the released files (step 1 of 2; step 2 is site/build_fp.mjs).

  python scripts/build_site_data.py RELEASE_DIR SITE_BUILD_DIR
"""
import json, math, sys
from pathlib import Path
import numpy as np, pandas as pd

TIERS = ["A", "B", "C", "X"]


def clean(v):
    if v is None or (isinstance(v, float) and math.isnan(v)): return None
    return v


def main(rel, out):
    rel, out = Path(rel), Path(out); out.mkdir(parents=True, exist_ok=True)
    d = pd.concat([pd.read_parquet(rel / "data" / f) for f in ("orexp_commercial.parquet", "orexp_non_commercial.parquet")], ignore_index=True)
    tier_rank = d.tier.map({t: i for i, t in enumerate(TIERS)})
    d = d.assign(_t=tier_rank).sort_values(["_t", "record_id"]).reset_index(drop=True)
    structs = d.loc[d.smiles.notna(), ["smiles", "inchikey"]].drop_duplicates("smiles").reset_index(drop=True)
    sid = {s: i for i, s in enumerate(structs.smiles)}
    lics = sorted(d.licence.unique()); solvs = d.solvent.fillna("").value_counts().index.tolist()
    units = sorted(d.concentration_unit.fillna("").unique())
    num = lambda c, nd: [None if pd.isna(x) else round(float(x), nd) for x in d[c]]
    txt = lambda c: d[c].fillna("").astype(str).tolist()
    meta = {
        "id": txt("record_id"), "name": txt("compound_name"), "label": txt("compound_label"),
        "val": num("value_deg", 3), "T": num("temperature_C", 1), "wl": num("wavelength_nm", 1), "c": num("concentration", 4),
        "cu": [units.index(u) for u in d.concentration_unit.fillna("")], "units": units,
        "sol": [solvs.index(s) for s in d.solvent.fillna("")], "solvs": solvs, "solraw": txt("solvent_raw"),
        "tier": [TIERS.index(t) for t in d.tier], "tiers": TIERS,
        "lic": [lics.index(l) for l in d.licence], "lics": lics,
        "doi": txt("doi"), "pmcid": txt("pmcid"), "part": [1 if p == "si" else 0 for p in d.source_part],
        "lit": d.literature_value.astype(int).tolist(), "sx": d.sign_explicit.astype(int).tolist(),
        "s": [sid.get(s, -1) if isinstance(s, str) else -1 for s in d.smiles],
        "smiles": structs.smiles.tolist(), "inchikey": structs.inchikey.fillna("").tolist(),
    }
    (out / "meta.json").write_text(json.dumps(meta, separators=(",", ":")))
    snip = [s if isinstance(s, str) else None for s in d.snippet]
    (out / "snippets.json").write_text(json.dumps(snip, separators=(",", ":"), ensure_ascii=False))
    exp = d[~d.literature_value & d.value_deg.notna()]
    sl = np.sign(exp.value_deg) * np.log10(1 + exp.value_deg.abs())
    edges = np.round(np.arange(-4, 4.0001, 0.1), 2)
    hist, _ = np.histogram(sl.clip(-3.999, 3.999), edges)
    top = d.solvent.fillna("not stated").value_counts().head(8)
    lclass = np.where(d.licence.isin(["CC BY", "CC0", "CC BY-ND"]), "CC BY / CC0 / BY-ND", "NC")
    tl = pd.crosstab(d.tier, lclass).reindex(TIERS).fillna(0).astype(int)
    explore = {
        "records": len(d), "articles": int(d.pmcid.nunique()), "structures": len(structs),
        "tierA": int((d.tier == "A").sum()), "experimental": int((~d.literature_value).sum()),
        "signed_log": {"edges": edges.tolist(), "counts": hist.tolist()},
        "solvents": [[k, int(v)] for k, v in top.items()],
        "tier_licence": {"tiers": TIERS, "classes": tl.columns.tolist(), "counts": tl.values.tolist()},
    }
    (out / "explore.json").write_text(json.dumps(explore, separators=(",", ":")))
    print({k: v for k, v in explore.items() if not isinstance(v, (dict, list))})


if __name__ == "__main__":
    main(*sys.argv[1:3])
