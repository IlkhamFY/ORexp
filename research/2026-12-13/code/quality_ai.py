"""Read-only AI audit of ORexp v0.3. Run: python code/quality_ai.py.

CSV rows are screen hits, not corrections. Only numerical and categorical
evidence leaves this script, never snippets, source names or withheld values.
"""
from collections import Counter
import json
import os
from pathlib import Path
import re

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
import pandas as pd
import pyarrow as pa
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
ROOT = Path(os.environ.get("OREXP_DATA", "cache/release"))
AUDIT, RESULTS = Path("audit"), Path("results")
ID = ["record_id", "pmcid", "licence", "source_part", "tier", "value_deg", "idx", "unit_value"]
CONDITIONS = ["temperature_C", "wavelength_nm", "concentration", "concentration_unit", "solvent"]
KEY = ["inchikey", "solvent"]
MARK = re.compile(r"\[\s*[αa]?\s*\]|Specific rotation", re.I)
LIT = re.compile(r"\blit\d*\b", re.I)


def load():
    def read(name):
        return pd.read_parquet(ROOT / "data" / f"orexp_{name}.parquet")

    rows = pd.concat([read("commercial"), read("non_commercial")], ignore_index=True)
    units = read("benchmark_units").reset_index(names="idx")
    links = read("benchmark_unit_records")
    public = units[~units.withheld]
    fields = KEY + ["idx", "value", "smiles", "ee_text", "n_meas"]
    mapping = links[~links.withheld].merge(public[fields], on=KEY, validate="many_to_one")
    assert len(mapping) == (~links.withheld).sum() and mapping.idx.nunique() == len(public)
    check = rows.set_index("record_id").loc[mapping.record_id]
    assert check.tier.eq("A").all() and check.wavelength_nm.eq(589).all()
    for field in ["pmcid", "inchikey", "solvent", "value_deg"]:
        assert np.array_equal(check[field].fillna("unknown"), mapping[field])
    assert rows.snippet.notna().eq(rows.licence.isin(["CC BY", "CC0"])).all()
    index = mapping.set_index("record_id")
    rows["idx"] = rows.record_id.map(index.idx).astype("Int64")
    rows["unit_value"] = rows.record_id.map(index.value)
    rows["unit_smiles"] = rows.record_id.map(index.smiles)
    rows["unit_ee"] = rows.record_id.map(index.ee_text)
    rows["unit_n"] = rows.record_id.map(index.n_meas).astype("Int64")
    return rows, units


def export(frame, name, fields):
    out = frame[ID + fields].sort_values("record_id", kind="stable").copy()
    out.insert(0, "evidence", "[VERIFIED] AI audit screen")
    out.to_csv(AUDIT / f"quality_{name}.csv", index=False)


def counts(frame):
    return {"records": len(frame), "papers": frame.pmcid.nunique(), "units": frame.idx.nunique()}


def marker(row):
    # In v0.3 a non-truncated Tier A snippet starts 160 characters before the mark.
    s = row.snippet
    pos = 160 if row.snippet_char_start else MARK.search(s).start()
    assert MARK.match(s, pos), row.record_id
    return pos


def concentration(rows, units):
    d = rows.copy()
    unit = d.concentration_unit.str.replace(r"\s", "", regex=True)
    mg = unit.isin(["mg/mL", "mgmL-1"])
    gram = unit.isin(["g/100mL(assumed)", "g/100mL", "g/dL"])
    pct = unit.eq("%")
    assert (mg | gram | pct).all()
    d["c_g_per_100mL"] = d.concentration.where(~pct) / np.where(mg, 10, 1)
    low, high = d.concentration.lt(.01), gram & d.concentration.gt(20)
    assert (low | high).equals(d.c_g_per_100mL.lt(.01) | d.c_g_per_100mL.gt(20))
    d["screen"] = np.select([low, high, pct], ["low", "high", "percent_basis"], default="")
    # Restrict to the first parenthesis after the focal mark. Later mentions
    # of mg/mL can describe a different spectrum (e.g. CD), not the rotation.
    conc = re.compile(r"^[^(]{1,48}\(\s*(?:c\s*[:=]?\s*)?(\d*\.?\d+)"
                      r"\s*((?:m|µ|μ)?g\s*(?:/|·)?\s*(?:100\s*)?[md]l(?:\s*[-−]1)?|%)?", re.I)

    def parenthesis(r):
        if pd.isna(r.snippet):
            return "not_visible", ""
        pos = marker(r) if r.tier == "A" else 160
        m = conc.match(r.snippet[pos:]) if MARK.match(r.snippet, pos) else None
        if not m or float(m[1]) != r.concentration:
            return "no_exact_match", ""
        return "c_matches", re.sub(r"\s", "", m[2] or "").lower()

    d[["parenthesis", "explicit_unit_token"]] = [parenthesis(r) for r in d.itertuples()]
    assumed = unit.str.endswith("(assumed)")
    matched = assumed & d.parenthesis.eq("c_matches")
    other_unit = matched & ~d.explicit_unit_token.isin(["", "g/100ml", "g/dl"])
    d.loc[other_unit, "screen"] += ";other_explicit_unit"
    flagged = low | high | pct | other_unit
    export(d[flagged], "concentration", CONDITIONS + [
        "c_g_per_100mL", "screen", "parenthesis", "explicit_unit_token"])
    control = d[d.pmcid.eq("PMC3915196")]
    export(control, "mg_control", CONDITIONS + ["c_g_per_100mL"])
    assert control.concentration_unit.eq("mg/mL").all() and control.wavelength_nm.isna().all()
    assert not units.inchikey.isin(control.inchikey.dropna()).any()
    # Confirm conversion against public unit metadata without guessing a
    # percent basis or inferring concentrations for withheld measurements.
    groups = d[d.idx.notna()].groupby("idx")
    n = groups.c_g_per_100mL.count()
    complete = n.index[units.n_meas.loc[n.index].eq(n)]
    med = groups.c_g_per_100mL.median().loc[complete]
    assert np.allclose(med, units.conc.loc[complete])
    categories = {"low": low, "high": high, "percent_basis": pct, "other_explicit_unit": other_unit,
                  "all": flagged, "tail": low | high, "mg": mg, "assumed": assumed, "matched_assumed": matched}
    summary = {k: {"public": counts(d[m]), "A": counts(d[m & d.tier.eq("A")])}
               for k, m in categories.items()}
    summary.update(complete_unit_medians=len(complete), visible_matches=counts(d[flagged & d.parenthesis.eq("c_matches")]),
                   control=counts(control),
                   control_A=counts(control[control.tier.eq("A")]),
                   control_matching_keys=int(units.inchikey.isin(control.inchikey.dropna()).sum()))
    masks = {k: units.idx.isin(d.loc[m, "idx"]).to_numpy()
             for k, m in categories.items() if k in ("tail", "all", "mg")}
    assert np.array_equal(masks["mg"][~units.withheld], units.any_mgml[~units.withheld])
    return summary, masks


def sensitivity(units, masks):
    """Fixed predictions, any contributing screen hit excludes a whole unit.

    Pooled article OOF scores, same article bootstrap draws across all
    variants. The enantiomer sensitivity is secondary, pooled test appearances
    (some units recur); all appearances of one article share a weight.
    """
    tables = []
    for filename, split, fields in [
        ("preds_extra_lgbm", "article_r0", ("q_aug", "q_chiral", "q_achiral")),
        ("preds_fp_all", "enantiomer", ("logabs_pred_aug", "logabs_pred", "logabs_pred_achiral")),
    ]:
        p = pd.read_parquet(ROOT / "predictions" / f"{filename}.parquet")
        p = p[p.split.eq(split)]
        if split == "article_r0":
            assert np.array_equal(p.sort_values("idx").idx, units.idx)
            assert np.array_equal(p.fold, units.fold_article_r0.loc[p.idx])
        else:
            assert set(p.seed) == set(range(5)) and not p.duplicated(["seed", "idx"]).any()
        p = p[~units.withheld.to_numpy()[p.idx]].reset_index(drop=True)
        u = units.loc[p.idx].reset_index(drop=True)
        assert np.allclose(u.logabs, np.log10(1 + u.value.abs()))
        groups, keys = pd.factorize(u.article)
        keep = np.stack([np.ones(len(p), dtype=bool), *(~m[p.idx] for m in masks.values())], axis=1)
        errors = np.abs(p[list(fields)].to_numpy() - u.logabs.to_numpy()[:, None])
        # For each article and filter collect n and error sums for all models.
        totals = np.zeros((len(keys), keep.shape[1], 1 + len(fields)))
        np.add.at(totals, groups, keep[:, :, None] * np.column_stack((np.ones(len(p)), errors))[:, None, :])

        def mae(sums):
            return sums[..., 1:] / sums[..., :1]

        scores = mae(totals.sum(axis=0))
        rng = np.random.default_rng(20261213)
        boot = np.stack([mae(totals[rng.integers(len(keys), size=len(keys))].sum(axis=0))
                         for _ in range(2000)])
        lo, hi = np.percentile(boot - boot[:, :1], [2.5, 97.5], axis=0)
        for i, screen in enumerate(masks, 1):
            dropped = u[~keep[:, i]]
            for j, field in enumerate(fields):
                tables.append(dict(evidence="[VERIFIED] AI audit", split=split, prediction=field,
                                   exclude=screen, appearances=len(u), units=u.idx.nunique(),
                                   articles=len(keys), dropped_appearances=len(dropped),
                                   dropped_units=dropped.idx.nunique(), dropped_articles=dropped.article.nunique(),
                                   mae=scores[0, j], mae_dropped=errors[~keep[:, i], j].mean(),
                                   mae_retained=scores[i, j], delta=scores[i, j] - scores[0, j],
                                   delta_lo=lo[i, j], delta_hi=hi[i, j]))
    pd.DataFrame(tables).to_csv(RESULTS / "quality_mae.csv", index=False)


EE = re.compile(r"\be\.?e\.?\s*[=:<>≥≤]?\s*(\d+(?:\.\d+)?)\s*%|(\d+(?:\.\d+)?)\s*%\s*e\.?e\b", re.I)


def ee_screen(visible):
    # Contrast two distinct percentages, not e.r. ratios. Exclude the
    # following HPLC analysis, which may return to the authors' own sample.
    checks = []
    for r in visible[visible.ee_context.notna()].itertuples():
        pos = marker(r)
        s = r.snippet
        lit = LIT.search(s, pos)
        second = MARK.search(s, pos + 5)
        if not lit or lit.start() <= pos + 10 or not second:
            continue
        before = list(EE.finditer(s, max(0, pos - 120), lit.start()))
        after = EE.search(re.split("HPLC", s[lit.start():], flags=re.I)[0])
        stored = EE.search(r.ee_context)
        if not before or not after or not stored:
            continue
        first, last, recorded = [float(m[1] or m[2]) for m in (before[-1], after, stored)]
        if first == last:
            continue
        assert recorded in (first, last)
        unit_values = [] if pd.isna(r.unit_ee) else [float(x or y) for x, y in EE.findall(r.unit_ee)]
        checks.append(dict(record_id=r.record_id, own_side_pct=first, comparison_side_pct=last,
                           comparison_lower_bound=">" in after[0] or "≥" in after[0],
                           stored_pct=recorded, matches_comparison=recorded == last,
                           unit_contains_stored_pct=recorded in unit_values,
                           own_offset=before[-1].start() - pos, comparison_offset=lit.start() + after.start() - pos))
    hits = visible.merge(pd.DataFrame(checks), on="record_id").sort_values("record_id")
    # Targeted AI audit: first eligible ID per article, then first ten IDs.
    sample = hits.drop_duplicates("pmcid").iloc[:10]
    hits["spot_check"] = hits.record_id.isin(sample.record_id)
    export(hits, "ee", list(checks[0])[1:] + ["spot_check"])
    conflicts = hits[hits.matches_comparison]
    return dict(visible_with_context=int(visible.ee_context.notna().sum()), contrast=counts(hits),
                matches_comparison=counts(conflicts), spot=counts(sample),
                retained_pct=counts(conflicts[conflicts.unit_contains_stored_pct]),
                switched_at_95=int(conflicts.own_side_pct.ge(95).ne(conflicts.stored_pct.ge(95)).sum()),
                spot_matches_comparison=int(sample.matches_comparison.sum()))


def literature_screen(a, visible):
    # A literal proximity hit is not an attribution. For directional
    # evidence require a preceding rotation AND a modifier on this one.
    evidence = []
    value = re.compile(r"([+-]\s*\d+(?:\.\d+)?)\s*°?\s*\(c")
    for r in visible.itertuples():
        pos = marker(r)
        s = r.snippet
        before, after = s[:pos], s[pos:]
        literal = [m.start() - pos for m in re.finditer(r"\blit\.", s, re.I)]
        reason = ""
        if MARK.search(before):
            if re.match(r"\[[αa]\][D\d.\s()]*lit\b", after, re.I):
                reason = "inline_lit"
            elif re.search(r"\blit\.?\s*\[\d+\]\.?\s*(?:m\. p\. \d+ °C[,;]\s*)?$", before, re.I):
                reason = "preceding_lit_reference"
            elif re.search(r"\[\d+\][.:,]?\s*$", before):
                reason = "preceding_numeric_reference"
        if literal or reason:
            near = min(literal, key=abs) if literal else None
            previous = None
            isomer = None
            earlier = None
            if reason:
                # The numeric value must belong to the focal, not the previous, mark.
                prior = before[list(MARK.finditer(before))[-1].end():]
                previous = float(value.search(prior)[1].replace(" ", ""))
                assert float(value.search(after)[1].replace(" ", "")) == r.value_deg, r.record_id
                if m := re.search(r"for \(([RS])\)-isomer", after):
                    isomer = m[1]
                    earlier = float(value.search(before)[1].replace(" ", ""))
            evidence.append(dict(record_id=r.record_id, nearest_lit_dot_offset=near,
                                 literal_within_60=near is not None and abs(near) <= 60,
                                 directional_screen=reason, immediately_previous_deg=previous,
                                 attributed_isomer=isomer, first_in_window_if_isomer_deg=earlier))
    hits = a.merge(pd.DataFrame(evidence), on="record_id")
    export(hits, "literature", CONDITIONS + ["literature_value", "flag", "unit_n", *list(evidence[0])[1:]])
    candidates = hits[hits.directional_screen.ne("")]
    assert not candidates.literature_value.any() and candidates.flag.isna().all()
    # Retain project controls without treating unavailable text as new evidence.
    prior = a[a.record_id.isin(["OR4c4055e046e1", "OR6e89c637a9a2", "OR848c60d2be73"])]
    export(prior, "reference_controls", CONDITIONS + ["inchikey", "literature_value", "flag", "snippet_verbatim"])
    return dict(literal_anywhere=counts(hits[hits.nearest_lit_dot_offset.notna()]),
                literal_near=counts(hits[hits.literal_within_60]), directional=counts(candidates),
                explicit=counts(candidates[candidates.directional_screen.ne("preceding_numeric_reference")]),
                sole_record=counts(candidates[candidates.unit_n.eq(1)]),
                reasons=candidates.directional_screen.value_counts().to_dict(),
                prior_controls=counts(prior))


def duplicates(a):
    fields = ["pmcid", "inchikey", "value_deg"]
    repeated = a[a.duplicated(fields, keep=False)]
    export(repeated, "duplicates", ["inchikey", *CONDITIONS, "flag", "snippet_verbatim"])
    return dict(**counts(repeated), groups=repeated.groupby(fields).ngroups,
                flagged_duplicate=int(repeated.flag.str.contains("duplicate_of", na=False).sum()),
                flagged_literature=int(repeated.flag.str.contains("unmarked_literature", na=False).sum()))


def sign_screen(rows):
    sign = r"\(\s*([+−–-])\s*\)"
    screens = {"initial_name": ("compound_name", "^" + sign), "any_name": ("compound_name", sign),
               "initial_label": ("compound_label", "^" + sign)}
    summary, save = {}, []
    for screen, (field, pattern) in screens.items():
        signs = rows[field].str.extract(pattern, expand=False)
        d = rows[signs.notna() & rows.value_deg.ne(0)].copy()
        d["screen"] = screen
        d["prefix_sign"] = np.where(signs.loc[d.index].eq("+"), 1, -1)
        d["record_conflict"] = d.prefix_sign.ne(np.sign(d.value_deg))
        d["unit_conflict"] = d.idx.notna() & d.prefix_sign.ne(np.sign(d.unit_value))
        a = d[d.tier.eq("A")]
        if screen == "initial_name":
            assert d.name_sign_check.notna().all() and len(d) == rows.name_sign_check.notna().sum()
            assert d.record_conflict.eq(d.name_sign_check.eq("mismatch")).all()
        summary[screen] = dict(public=counts(d), A=counts(a), public_conflict=counts(d[d.record_conflict]),
                               A_conflict=counts(a[a.record_conflict]), unit_conflict=counts(a[a.unit_conflict]))
        save.append(d[d.record_conflict | d.unit_conflict])
    export(pd.concat(save), "sign", ["screen", "prefix_sign", "sign_explicit", "name_sign_check",
                                     "wavelength_nm", "record_conflict", "unit_conflict"])
    return summary


# Uppercase descriptors in simple parenthesized lists. Allow omitted
# centres: the name's multiset must be contained in, not equal to, CIP.
LOCANT = r"(?:\d+[a-z]?[′']*)?[RSEZ]"
RS = re.compile(rf"\(({LOCANT}(?:,{LOCANT})*)\)")
DL = re.compile(r"(?<![A-Za-z])([dDlL])-([A-Za-z]+)")
# Local order, NOT CIP: L amino acid = N, side chain, carbonyl, H;
# D aldose = exocyclic carbon, preceding ring carbon, ring O, H.
FAMILIES = {
    "amino": (r"alan|argin|aspar|cyst|glutam|histid|isoleu|leuc|lysin|methion|phenylalan|phenylglyc|prol|"
              r"serin|seryl|threon|tryptoph|tyros|valin|valyl", "N[C@H]([#6])C(=O)[O,N]"),
    "hexopyranose": (r"(?:gluco|manno|galacto|rhamno|fuco|gulo|ido|altro|allo|talo|quino)pyrano",
                     "[C;!R][C@H]1OCCCC1"),
    "pentofuranose": (r"(?:ribo|arabino|xylo|lyxo)furano", "[C;!R][C@H]1OCCC1"),
}
QUERIES = {k: {"D": Chem.MolFromSmarts(sm), "L": Chem.MolFromSmarts(sm.replace("@", "@@"))}
           for k, (_, sm) in FAMILIES.items()}


def stereo_checks(name, smiles):
    named = "".join(c for token in RS.findall(re.sub(r"\s+", "", name)) for c in token if c in "RS")
    dl = DL.findall(name)
    if not named and not dl:
        return None
    m = Chem.MolFromSmiles(smiles)

    def labels():
        return "".join(a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode"))

    legacy = labels()
    for atom in m.GetAtoms():
        atom.ClearProp("_CIPCode")
    rdCIPLabeler.AssignCIPLabels(m)
    modern = labels()
    out = dict(name_RS=named, legacy_CIP=legacy, modern_CIP=modern,
               RS_conflict=bool(Counter(named) - Counter(modern)),
               legacy_conflict=bool(Counter(named) - Counter(legacy)), single=len(named) == len(modern) == 1,
               DL_token=bool(dl), DL_family="", name_DL="", graph_DL="", DL_conflict=False)
    if len(dl) == 1:
        letter, suffix = dl[0]
        for family, (stem, _) in FAMILIES.items():
            if not re.match(stem, suffix, re.I):
                continue
            matches = {(hit[1], label) for label, q in QUERIES[family].items()
                       for hit in m.GetSubstructMatches(q, useChirality=True)}
            if len(matches) == 1:
                _, observed = matches.pop()
                out.update(DL_family=family, name_DL=letter.upper(), graph_DL=observed,
                           DL_conflict=letter.upper() != observed)
    return out


def stereo_screen(a):
    evidence = []
    for r in a.itertuples():
        result = stereo_checks(r.compound_name, r.smiles)
        if pd.notna(r.unit_smiles) and r.unit_smiles != r.smiles:
            assert result == stereo_checks(r.compound_name, r.unit_smiles)
        if result:
            evidence.append(dict(record_id=r.record_id, **result))
    hits = a.merge(pd.DataFrame(evidence), on="record_id")
    rs = hits[hits.name_RS.ne("")]
    dl = hits[hits.DL_family.ne("")]
    # Include legacy-only diagnostics to distinguish implementation-sensitive calls.
    export(hits[hits.RS_conflict | hits.DL_conflict | hits.legacy_conflict], "stereo",
           ["cip_check", "structure_source", "inchikey", *list(evidence[0])[1:]])
    return dict(RS=counts(rs), single=counts(rs[rs.single]),
                single_conflict=counts(rs[rs.single & rs.RS_conflict]), RS_conflict=counts(rs[rs.RS_conflict]),
                legacy_only=counts(rs[rs.legacy_conflict & ~rs.RS_conflict]),
                DL_tokens=counts(hits[hits.DL_token]), DL=counts(dl), DL_conflict=counts(dl[dl.DL_conflict]),
                DL_families=dl.DL_family.value_counts().to_dict())


def main():
    AUDIT.mkdir(exist_ok=True)
    RESULTS.mkdir(exist_ok=True)
    rows, units = load()
    a = rows[rows.tier.eq("A")]
    visible = a[a.snippet.notna()]
    conc, masks = concentration(rows, units)
    sensitivity(units, masks)
    results = dict(evidence="[VERIFIED] AI audit screens, not adjudications", public=counts(rows),
                   A=counts(a), visible_A=counts(visible), concentration=conc,
                   A_with_ee=int(a.ee_context.notna().sum()),
                   ee=ee_screen(visible), literature=literature_screen(a, visible), duplicates=duplicates(a),
                   sign=sign_screen(rows), stereo=stereo_screen(a))
    (RESULTS / "quality.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
