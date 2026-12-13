"""AI audit of the highest-confidence errors. Screens are not causal diagnoses."""

import re
from pathlib import Path
import pandas as pd
from rdkit import Chem
from inputs import CACHE, DATA, OUT


def evidence(row):
    text = str(row.snippet or "").replace("−", "-").replace("–", "-")
    if not text.strip():
        return "not released"
    # Match the signed reported number, allowing spaces and omitted explicit plus.
    matches = [
        m
        for m in re.finditer(r"(?<![\d.])([+-]?)\s*(\d+(?:\.\d+)?)", text)
        if float((m[1] or "+") + m[2]) == row.value_deg
    ]
    if not matches:
        return "numeric token not localized"
    if any(
        re.search(
            r"(?i)\b(?:lit\.?|reported|reference compound)\b",
            text[max(m.start() - 55, 0) : m.start()],
        )
        for m in matches
    ):
        return "comparison cue before token"
    return "signed value compatible"


def main():
    d = pd.read_parquet(CACHE / "cohort.parquet").join(
        pd.read_parquet(CACHE / "support.parquet")
    )
    scores = pd.read_parquet(CACHE / "scores.parquet")
    scores["oriented"] = pd.read_parquet(CACHE / "alignment.parquet").oriented
    raw = pd.concat(
        [
            pd.read_parquet(DATA / "data" / f"orexp_{s}.parquet")
            for s in ["commercial", "non_commercial"]
        ],
        ignore_index=True,
    )
    mapping = pd.read_parquet(DATA / "data/orexp_benchmark_unit_records.parquet")
    raw = raw.drop(columns=["solvent"]).merge(
        mapping[["record_id", "solvent"]], on="record_id", validate="1:1"
    )
    raw["snippet"] = raw.snippet.fillna("")
    raw["compound_name"] = raw.compound_name.fillna("")
    lookup = raw.groupby(["inchikey", "solvent"])
    switch = d.groupby("inchikey").sign.nunique()
    rows = []
    texts = []
    for model in ["mirror", "3Danti", "oriented"]:
        p = scores[model].dropna()
        wrong = (
            (d.sign.loc[p.index] - p).abs().sort_values(ascending=False, kind="stable")
        )
        assert wrong.iloc[49] > 0.5
        for rank, i in enumerate(wrong.index[:50], 1):
            u = d.loc[i]
            mol = Chem.MolFromSmiles(u.smiles)
            records = lookup.get_group((u.inchikey, u.solvent))
            rec = (
                records.assign(dist=(records.value_deg - u.value).abs())
                .sort_values(["dist", "record_id"])
                .iloc[0]
            )
            stereoname = bool(
                re.search(
                    r"\b(?:[RrSs][ap]|[ap][RrSs]|atrop\w*|planar)\b", rec.compound_name
                )
            )
            charged = any(a.GetFormalCharge() != 0 for a in mol.GetAtoms())
            flags = dict(
                remote=u.all_sim < 0.4,
                small=abs(u.value) < 10,
                sign_varies_solvent=switch.loc[u.inchikey] > 1,
                axial_planar_cue=stereoname
                or any("ATROP" in str(b.GetStereo()) for b in mol.GetBonds()),
                separated_or_net_charged=u.fragments > 1 or u.charge != 0,
                local_formal_charge=charged,
                multicenter=u.centers >= 2,
                check_conflict=any(
                    (records[c] == "mismatch").any()
                    for c in ["name_sign_check", "cip_check", "hrms_formula_check"]
                ),
            )
            snippet = evidence(rec)
            rows.append(
                dict(
                    audit="AI audit",
                    model=model,
                    rank=rank,
                    idx=i,
                    record_id=rec.record_id,
                    pmcid=rec.pmcid,
                    licence=rec.licence,
                    records=";".join(records.record_id),
                    unit_value=u.value,
                    printed_value=rec.value_deg,
                    score=p[i],
                    solvent=u.solvent,
                    T=u["T"],
                    conc=u.conc,
                    ee=bool(u.ee_text),
                    centers=u.centers,
                    similarity=u.all_sim,
                    snippet_screen=snippet,
                    flags=";".join(k for k, v in flags.items() if v) or "unresolved",
                    **flags,
                )
            )
            if rec.snippet:
                texts.append(
                    f"{model} {rank} {rec.record_id} {rec.value_deg} {snippet}: {rec.snippet}"
                )
    z = pd.DataFrame(rows)
    z.to_csv(Path("audit") / "confident.csv", index=False)
    (CACHE / "case_windows.txt").write_text("\n".join(texts))
    s = z.assign(
        available=z.snippet_screen != "not released",
        unresolved=z["flags"] == "unresolved",
    )
    s.groupby("model").agg(
        {k: "sum" for k in [*flags, "available", "unresolved"]}
        | {"idx": "size", "pmcid": "nunique"}
    ).to_csv(OUT / "case_counts.csv")
    pd.crosstab(z.model, z.snippet_screen).to_csv(OUT / "case_tokens.csv")
    print(pd.crosstab(z.model, z.snippet_screen).to_string(), z.idx.nunique())


if __name__ == "__main__":
    main()
