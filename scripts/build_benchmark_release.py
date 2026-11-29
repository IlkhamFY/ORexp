"""Build the withheld-record list and the benchmark files of the public release.

  python scripts/build_benchmark_release.py FULL_TABLE.parquet RECORD_POSITIONS.parquet BENCHMARK_DIR OUT_DIR [SI_VERSIONS.json]

FULL_TABLE: full build table (all licences). RECORD_POSITIONS: record_id, file, pos (character position of the [α]
statement in the normalized article text). BENCHMARK_DIR: modelset.parquet, splits_extra.parquet, modelset_rows.parquet.

Outputs (OUT_DIR/data):
  orexp_withheld_records.parquet        identifiers of records from articles without an explicit CC licence
  orexp_benchmark_units.parquet         benchmark units with split columns; withheld units carry no value
  orexp_benchmark_unit_records.parquet  record -> unit map; values only for released records
"""
import gzip, json, re, sys
from pathlib import Path
import pandas as pd

CC = {"CC BY", "CC0", "CC BY-ND", "CC BY-NC", "CC BY-NC-ND", "CC BY-NC-SA"}
VALUE_COLS = ["value", "T", "conc", "any_mgml", "ee_text", "sign", "logabs"]


def pmc_version(path):
    try:
        head = (gzip.open(path, "rt", errors="replace") if path.endswith(".gz") else open(path, errors="replace")).read(3000)
        m = re.search(r"Article version:\s*(\d+)", head); return int(m.group(1)) if m else None
    except OSError:
        return None


def main(full, positions, bench, out, si_versions=None):
    out = Path(out) / "data"; out.mkdir(parents=True, exist_ok=True)
    d = pd.read_parquet(full); pos = pd.read_parquet(positions)
    released = d.licence.isin(CC)
    w = d.loc[~released, ["record_id", "pmcid", "doi", "source_part", "tier", "snippet_char_start", "snippet_char_end"]].merge(
        pos[["record_id", "file", "pos"]], on="record_id", how="left")
    assert w.pos.notna().all()
    w["mark_char"] = w.pos.astype(int)
    siv = json.load(open(si_versions)) if si_versions else {}
    w["pmc_version"] = [pmc_version(f) if p == "main" else siv.get(c) for f, p, c in zip(w.file, w.source_part, w.pmcid)]
    w["pmc_version"] = w.pmc_version.astype("Int64")
    w = w.drop(columns=["file", "pos"]).sort_values("record_id").reset_index(drop=True)
    w.to_parquet(out / "orexp_withheld_records.parquet", index=False)

    b = Path(bench)
    ms = pd.read_parquet(b / "modelset.parquet"); sp = pd.read_parquet(b / "splits_extra.parquet")
    rows = pd.read_parquet(b / "modelset_rows.parquet")
    assert (ms.inchikey.values == sp.inchikey.values).all() and (ms.solvent.values == sp.solvent.values).all()
    rows["withheld"] = ~rows.record_id.isin(d.loc[released, "record_id"])
    wk = rows.groupby(["inchikey", "solvent"]).withheld.all()
    units = pd.concat([ms, sp.drop(columns=["inchikey", "solvent"])], axis=1)
    units["withheld"] = [bool(wk.get((k, s), False)) for k, s in zip(units.inchikey, units.solvent)]
    for c in VALUE_COLS:
        units[c] = units[c].astype("float64") if c not in ("ee_text",) else units[c].astype(object)
        units.loc[units.withheld, c] = None
    units.to_parquet(out / "orexp_benchmark_units.parquet", index=False)
    rows.loc[rows.withheld, "value_deg"] = None
    rows.to_parquet(out / "orexp_benchmark_unit_records.parquet", index=False)
    st = {"withheld_records": len(w), "withheld_main": int((w.source_part == "main").sum()), "withheld_si": int((w.source_part == "si").sum()),
          "benchmark_units": len(units), "benchmark_units_withheld": int(units.withheld.sum()),
          "benchmark_unit_records": len(rows), "benchmark_unit_records_withheld": int(rows.withheld.sum())}
    (out / "benchmark_counts.json").write_text(json.dumps(st, indent=1) + "\n"); print(st)


if __name__ == "__main__":
    main(*sys.argv[1:6])
