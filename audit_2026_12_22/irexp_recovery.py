"""The ORexp recovery rule applied unchanged to IRexp: a band list takes the place of the [α] statement.

  python irexp_recovery.py WORK_DIR        needs WORK_DIR/hf/IRexp/*.jsonl.gz and the article texts of IRexp in WORK_DIR/txt
"""
import collections, json, pickle, re
from multiprocessing import Pool

import pandas as pd
from rdkit import Chem
import prototype_recovery as R, textscan as T

R.OUT = R.W / "recovery_irexp"
PART = {"pmc_v4": "main", "si_2026": "si"}


def load():
    return pd.concat([pd.read_json(R.W / "hf/IRexp" / f"irexp_{k}.jsonl.gz", lines=True) for k in ("commercial", "non_commercial", "sharealike")], ignore_index=True)


def _scan(a):
    k, recs = a; raw = T.load(R.W / "txt", *k)
    if raw is None: return k, None, []
    t = T.marked(raw); pos = []
    for i, bands in recs:                                       # a band list is placed only if its first four values occur once in this order
        b = [str(int(x)) for x in bands]
        q = [m.start() for m in re.finditer(r"(?<!\d)" + r"(?:\.\d+)?[^\d]{1,28}?".join(b[:4]) + r"(?!\d)", t)] if len(b) > 2 else []
        if len(q) == 1: pos.append((i, q[0]))
    return k, [(s, e, x) + T.labels(t, s, e) for s, e, x in T.runs(t)], pos


def main():
    R.OUT.mkdir(parents=True, exist_ok=True); d = load(); f = R.OUT / "scan.pkl"
    if not f.exists():
        J = [((p, PART[s]), list(zip(v.index, v["ir_bands_cm-1"]))) for (p, s), v in d[d.pmcid.notna()].groupby(["pmcid", "source_set"]) if s in PART]; runs, pos = {}, {}
        with Pool() as pool:
            for k, r, p in pool.imap_unordered(_scan, J, chunksize=8):
                if r is not None: runs[k] = r; pos.update({i: (k, q) for i, q in p})
        f.write_bytes(pickle.dumps((runs, pos, {})))
    if not (R.OUT / "best.pkl").exists(): R.opsin_spans()
    R.entries(); S = collections.defaultdict(collections.Counter); new = []
    for i, (first, cand, ev) in pickle.loads((R.OUT / "entries.pkl").read_bytes()).items():
        c, w = R.pick_verified(first, cand, None); s = d.at[i, "smiles"]; has = isinstance(s, str)
        g = f"tier {d.at[i, 'structure_tier']}, {'OCSR' if str(d.at[i, 'structure_method']).startswith('ocsr') else 'text'}" if has else "no structure"
        S[g]["placed"] += 1; S[g][w] += 1
        if c and has: S[g]["exact"] += c["key"] == d.at[i, "inchikey"]; S[g]["skeleton"] += c["key"][:14] == d.at[i, "inchikey"][:14]
        if c and not has and Chem.GetFormalCharge(Chem.MolFromSmiles(c["smi"])) >= 0: new.append((d.at[i, "id"], R.info(c["smi"])[3], c["key"], c["norm"], d.at[i, "structure_tier"] == "X"))
    n = pd.DataFrame(new, columns=["id", "smiles", "inchikey", "name", "was_quarantined"]); n.to_parquet(R.OUT / "recovered.parquet")
    o = {"records": len(d), "with_structure": int(d.smiles.notna().sum()), "no_structure": int(d.smiles.isna().sum()), "tiers": d.structure_tier.fillna("none").value_counts().to_dict(), "by_released_status": {k: dict(v) for k, v in sorted(S.items())},
         "new_verified_structures": {"records": len(n), "of_which_quarantined_before": int(n.was_quarantined.sum()), "distinct": int(n.inchikey.nunique()), "new_to_IRexp": len(set(n.inchikey) - set(d.inchikey.dropna()))}}
    (R.OUT / "results_irexp.json").write_text(json.dumps(o, indent=1)); print(json.dumps(o, indent=1))


if __name__ == "__main__":
    main()
