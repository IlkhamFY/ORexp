"""Build the public ORexp files from the full build table.

  python scripts/build_release.py FULL_TABLE.parquet OUT_DIR

Records are kept only when the source article carries an explicit Creative Commons
licence. Records with no established licence (or a text-and-data-mining-only
statement) are not released. Source excerpts are kept verbatim only for CC BY / CC0
articles; for all other records the excerpt is replaced by character offsets into the
normalized article text.

Outputs (OUT_DIR/data):
  orexp_commercial.parquet       CC BY, CC0 and CC BY-ND records (ND rows marked)
  orexp_non_commercial.parquet   CC BY-NC, CC BY-NC-ND and CC BY-NC-SA records
  SHA256SUMS.txt, counts.json
"""
import hashlib, json, sys
from pathlib import Path
import pandas as pd

COLUMNS = [
    "record_id", "pmcid", "doi", "source_part", "licence", "licence_class", "nd_source_licence",
    "value_deg", "sign_explicit", "temperature_C", "wavelength_nm", "concentration", "concentration_unit",
    "solvent_raw", "solvent", "compound_name", "compound_label", "attribution",
    "smiles", "inchikey", "structure_source", "n_stereocentres", "n_unassigned_stereocentres",
    "hrms_formula_check", "cip_check", "name_sign_check", "racemic_or_relative_name", "structure_flag",
    "literature_value", "table_like", "ee_context", "tier", "flag",
    "snippet", "snippet_verbatim", "snippet_char_start", "snippet_char_end",
]
COMMERCIAL = {"CC BY", "CC0", "CC BY-ND"}
NON_COMMERCIAL = {"CC BY-NC", "CC BY-NC-ND", "CC BY-NC-SA"}
VERBATIM = {"CC BY", "CC0"}


def main(src, out):
    d = pd.read_parquet(src)
    lic = d["licence"].fillna("")
    d["nd_source_licence"] = lic.str.contains("ND")
    d.loc[~lic.isin(VERBATIM), "snippet"] = None
    d["snippet_verbatim"] = lic.isin(VERBATIM)
    out = Path(out) / "data"; out.mkdir(parents=True, exist_ok=True)
    parts = {"orexp_commercial.parquet": d[lic.isin(COMMERCIAL)], "orexp_non_commercial.parquet": d[lic.isin(NON_COMMERCIAL)]}
    counts = {"input_records": len(d), "not_released_no_explicit_cc_licence": int((~lic.isin(COMMERCIAL | NON_COMMERCIAL)).sum())}
    sums = []
    for name, part in parts.items():
        part = part[COLUMNS].sort_values("record_id").reset_index(drop=True)
        part.to_parquet(out / name, index=False, compression="zstd")
        counts[name] = {"records": len(part), "articles": int(part.pmcid.nunique()),
                        "by_licence": part.licence.value_counts().to_dict(), "by_tier": part.tier.value_counts().sort_index().to_dict(),
                        "with_structure": int(part.smiles.notna().sum())}
        sums.append(f"{hashlib.sha256((out / name).read_bytes()).hexdigest()}  {name}")
    (out / "SHA256SUMS.txt").write_text("\n".join(sums) + "\n")
    (out / "counts.json").write_text(json.dumps(counts, indent=1) + "\n")
    print(json.dumps(counts, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:3])
