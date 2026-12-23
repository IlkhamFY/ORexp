"""Overlap of ORexp with IRexp and the open ion-transport table; entry-level IR/[α] links; structure propagation tests.

  python crosslinks.py WORK_DIR [ion_transport_open.csv]        after prototype_recovery.py and irexp_recovery.py
"""
import collections, json, pickle, re, sys
from multiprocessing import Pool

import pandas as pd
import irexp_recovery as I, prototype_recovery as R, textscan as T

OR = R.W / "recovery"; HDR = re.compile(r"(?:^|[¶.;:)\]])[\s¶]*$")


def _link(a):
    """A band list and an [α] value belong to one compound when no heading, no other [α] and at most one 1H NMR list lie between."""
    k, ir, al, runs, best = a; t = T.marked(T.load(R.W / "txt", *k)); out = []
    heads = [r[0] for r in runs if r[1] - r[0] > 14 and ((r[3] or r[4]) and HDR.search(t[max(0, r[0] - 6):r[0]]) or (t[max(0, r[0] - 1):r[0]] == "¶" and r[2] in best and t[r[1]:r[1] + 1] in "¶"))]
    for i, q in ir:
        c = []
        for r, p in al:
            lo, hi = min(p, q), max(p, q)
            if hi - lo <= 4500 and not any(lo < h < hi for h in heads) and not any(lo < x < hi for y, x in al if y != r) and len(R.H1.findall(t[lo:hi])) <= 1: c.append((hi - lo, r))
        if c: out.append((i, min(c)[1]))
    return out


def main():
    d, i = R.released(), I.load(); F = pd.read_parquet(OR / "recovered.parquet"); O = {}; both = set(d.pmcid) & set(i.pmcid.dropna()); L = d.compound_label.map(R.norm); s = d.smiles.notna()
    O["articles"] = {"ORexp": d.pmcid.nunique(), "IRexp": i.pmcid.nunique(), "shared": len(both)}
    a = set(zip(d.pmcid[s], d.inchikey[s])); h = i.smiles.notna() & i.pmcid.notna(); b = set(zip(i.pmcid[h], i.inchikey[h])); O["pmcid_inchikey"] = {"ORexp": len(a), "IRexp": len(b), "shared": len(a & b), "shared_skeleton": len({(x, y[:14]) for x, y in a} & {(x, y[:14]) for x, y in b})}
    il = i.si_label.map(R.norm); a = {x for x in zip(d.pmcid, L) if x[1]}; b = {x for x in zip(i.pmcid, il) if x[1] and isinstance(x[0], str)}; O["pmcid_label"] = {"ORexp": len(a), "IRexp": len(b), "shared": len(a & b)}
    def table(p, l, k): return pd.DataFrame({"p": p, "l": l, "k": k}).groupby(["p", "l"]).k.agg(set).to_dict()
    m, n = (L != "") & s, (il != "") & h; to, ti = table(d.pmcid[m], L[m], d.inchikey[m]), table(i.pmcid[n], il[n], i.inchikey[n])
    for g, u in (("label_only", d.compound_name.isna() & (L != "") & ~s), ("named", d.compound_name.notna() & (L != "") & ~s)):
        O[f"{g}_same_label_in_article"] = {"rows": int(u.sum()), "one_structure_in_ORexp": sum(len(to.get(x, ())) == 1 for x in zip(d.pmcid[u], L[u])), "one_structure_in_IRexp": sum(len(ti.get(x, ())) == 1 for x in zip(d.pmcid[u], L[u]))}
    c = collections.Counter()
    for _, g in d[m].groupby([d.pmcid[m], L[m]]):
        k = list(g.inchikey)
        for q in range(len(k)) if len(k) > 1 else ():
            r = set(k[:q] + k[q + 1:]); c["tested"] += len(r) == 1; c["agree"] += r == {k[q]}
    O["blind_label_propagation"] = dict(c)
    runs, po, _ = pickle.loads((OR / "scan.pkl").read_bytes()); best = pickle.loads((OR / "best.pkl").read_bytes()); _, pi, _ = pickle.loads((R.W / "recovery_irexp/scan.pkl").read_bytes()); A, B = collections.defaultdict(list), collections.defaultdict(list)
    for r, (k, p) in po.items(): A[k].append((r, p))
    for x, (k, q) in pi.items():
        if k in A: B[k].append((x, q))
    with Pool() as pool: links = [x for y in pool.imap_unordered(_link, [(k, v, A[k], runs[k], {x[2]: 1 for x in runs[k] if x[2] in best}) for k, v in B.items()], chunksize=8) for x in y]
    new = pd.read_parquet(R.W / "recovery_irexp/recovered.parquet").set_index("id").inchikey; c = collections.Counter(); ag = collections.defaultdict(collections.Counter)
    for x, r in links:
        o = "Tier A" if d.tier[r] == "A" else "other structure" if s[r] else "newly verified" if F.tier[r] == "A_verified" else "unresolved"; hs = isinstance(i.at[x, "smiles"], str); c[f"[α] {o} | IR {'structure' if hs else 'newly verified' if i.at[x, 'id'] in new.index else 'no structure'}"] += 1
        if o == "Tier A" and hs: g = ag[f"IR tier {i.at[x, 'structure_tier']} {'OCSR' if str(i.at[x, 'structure_method']).startswith('ocsr') else 'text'}"]; g["n"] += 1; g["exact"] += i.at[x, "inchikey"] == d.inchikey[r]; g["skeleton"] += i.at[x, "inchikey"][:14] == d.inchikey[r][:14]
    e = pickle.loads((OR / "entries.pkl").read_bytes()); ix = [x for x, _ in links]
    O["same_entry_links"] = {"links": len(links), "ORexp_records": len({r for _, r in links}), "with_mass_evidence": sum(bool(e[r][2]["formulas"] or e[r][2]["mz"]) for _, r in links if r in e), "with_NMR_in_IRexp": int((i.h_nmr[ix].notna() | i.c_nmr[ix].notna()).sum()), "status": dict(sorted(c.items())), "IRexp_structure_vs_ORexp_tier_A": {k: dict(v) for k, v in sorted(ag.items())}}
    if len(sys.argv) > 2:
        t = pd.read_csv(sys.argv[2], low_memory=False); q = set(t.doi.dropna().str.lower()); O["ion_transport"] = {"rows": len(t), "articles": len(q), "shared_with_ORexp": len(q & set(d.doi.dropna().str.lower())), "shared_with_IRexp": len(q & set(i.doi.dropna().str.lower())), "structure_linked_rows": int(t.structure_id.notna().sum())}
    (R.W / "recovery/results_crosslinks.json").write_text(json.dumps(O, indent=1, ensure_ascii=False)); print(json.dumps(O, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
