"""Structure recovery prototype for ORexp: every unresolved record, measured, not estimated.

  python prototype_recovery.py WORK_DIR [scan] [opsin] [entries] [recover] [report] [recheck]      (default: all stages)

WORK_DIR must hold
  hf/ORexp/orexp_{commercial,non_commercial}.parquet   released files
  txt/{main,si}/PMCxxxx.txt.gz                         article text, from fetch_text.py
  opsin.jar                                            OPSIN CLI >= 2.10
  np.duckdb, syn.duckdb, bulk/CID-SMILES.gz            optional: lookup.build / lookup.build_synonyms (NP and trivial names)

Rule for acceptance. A name is only a hypothesis. It becomes class V1 when the structure built from it matches an HRMS or
elemental-analysis formula, or an m/z value, printed in the same compound entry; the check never looks at the name. V2 means the
entry prints no mass data (the release accepts OPSIN structures in that case too). Entries end where the next compound begins.
"""
import bisect, collections, json, pickle, random, re, sys
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

import axial, evidence as E, names as N, peptides as P, textscan as T

RDLogger.DisableLog("rdApp.*")
W = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("work")
OUT = W / "recovery"
H1 = re.compile(r"(?<!\d)1[\s¶]?H[\s¶\-{}]{0,4}(?:\{[^}]{0,6}\})?(?:-|\s)?N\.?M\.?R|¹H[\s-]{0,2}NMR|(?<!C )NMR[\s¶]{0,2}\((?:CDCl3|CD3OD|DMSO)[^)]{0,20}\)[\s:]*δ\s?\d\.", re.I)
AFTER = re.compile(r"1\s?H[\s¶-]{0,3}NMR|IR\b|HRMS|HR-?ESI|m/z|UV\b|δ|νmax|Rf\b|HPLC|Anal", re.I)
SENT = re.compile(r"(?:[.;:)\]]|^|¶|\d)[\s¶]*(?:\(?[+\-±]\)?-?)?$")
NEWH = re.compile(r"(?:^|[.;:¶\d])[\s¶]*(?:(?:[Cc]ompound|[Pp]roduct|[Ii]somer)\s+\(?\d|[A-Z(][^.;¶]{3,110}\(\s*(?:[A-Z]{0,2}-?)?\d{1,3}[a-z]{0,2}['′]?\s*\)\s*(?:[.:,;¶]|[A-Z])|[A-Z][^.;¶]{12,160}¶[^.;¶]{0,30}(?:\(|[A-Z]))")
PAIR = re.compile(r"(?:\)\s*-?\s*(?:and|or|/|&)|\b(?:and|or))[\s¶]+$")       # "(3S,5S)- and (3S,5R)-...": one heading, two isomers
LAB = r"((?:(?:ent|epi|rac|iso|[RS]|\([RS]\)|\([+\-±]\)|\((?:\d+[RS],?)+\))-)?(?:[A-Z]{1,3}-?)?\d{1,3}[a-zA-Z]{0,3}['′]?)"
PROD = re.compile(r"(?:compound|product|gave|give|afford(?:ed|ing)?|yield(?:ed|ing)?|furnish(?:ed)?|provid(?:ed|ing)|provide|deliver(?:ed)?|obtain(?:ed)?|lactone|alcohol|ester|amide|acid|ketone|amine|aldehyde|lactam|ether|diol)\s+(?:the\s+|title\s+|desired\s+|product\s+|compound\s+|pure\s+|[a-z\-]+\s+){0,5}\(?" + LAB + r"\)?(?=\s*(?:\(|as\b|in\b|\[|:|,|\.|was\b))")
SALT = re.compile(r"chloride|bromide|iodide|salt|triflate|tetrafluoro|hexafluoro|acetate|tosylate|ium\b|sulfonate|formate|oxalate|tartrate|phosphate|sulfate|hydro", re.I)
GEM = Chem.MolFromSmarts("[CX4]([OX2H])[OX2H]")
norm = lambda l: re.sub(r"[^a-z0-9]", "", str(l).lower()) if isinstance(l, str) else ""


def released():
    d = pd.concat([pd.read_parquet(W / "hf/ORexp" / f"orexp_{k}.parquet") for k in ("commercial", "non_commercial")], ignore_index=True)
    return d.set_index("record_id")


@lru_cache(None)
def info(smiles):
    """(InChIKey, stereocentres, unassigned stereocentres, canonical SMILES)"""
    m = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else None
    if m is None: return None
    c = Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False)
    return Chem.MolToInchiKey(m), len(c), sum(x[1] == "?" for x in c), Chem.MolToSmiles(m)


class Opsin:
    """Cached OPSIN calls. Isotope guard: OPSIN 2.10 reads a small-capital 'α-d-' sugar prefix as deuterium."""
    def __init__(self):
        self.f = OUT / "opsin_cache.pkl"; self.c = pickle.loads(self.f.read_bytes()) if self.f.exists() else {}

    def run(self, names):
        import subprocess
        todo = sorted({n for n in names if n not in self.c and len(n) < 600})
        for i in range(0, len(todo), 200000):
            b = [re.sub(r"[\r\n\x0b\x0c\x85\u2028\u2029]", " ", n) or "?" for n in todo[i:i + 200000]]
            p = subprocess.run(["java", "-Xmx3g", "-jar", str(W / "opsin.jar"), "-osmi", "-t", "3"], input="\n".join(b) + "\n", capture_output=True, text=True)
            o = [l for l in p.stdout.split("\n") if not l.startswith("WARNING: sun.reflect")]
            o = o[:-1] if o and o[-1] == "" else o
            if len(o) != len(b): raise RuntimeError(f"OPSIN returned {len(o)} lines for {len(b)} names")
            self.c.update(zip(todo[i:i + 200000], (x or None for x in o)))

    def get(self, name, original=None):
        s = self.c.get(name); return s if s and N.isotope_ok(original or name, s) else None

    def save(self): self.f.write_bytes(pickle.dumps(self.c))


# ---- 1. scan: name spans in every article, and every record placed in the text --------------------------------------------------
def _scan(a):
    (p, part), rows = a
    raw = T.load(W / "txt", p, part)
    if raw is None: return None
    m = T.marked(raw); runs = [(s, e, x) + T.labels(m, s, e) for s, e, x in T.runs(m)]; pos = []; before = {}
    if rows:
        n = T.rw.normalize(raw); at = []
        for rid, s, e, sn in rows:
            q = s
            if isinstance(sn, str) and n[s:e].strip() != sn.strip():
                i = n.find(sn.strip()); q = i if i >= 0 else None
            if q is None: continue
            w = n[q:q + 260]; ms = [x.start() for x in E.ALPHA.finditer(w)]; off = min(ms, key=lambda x: abs(x - 160)) if ms else 160
            at.append((rid, q + off)); before[rid] = n[max(0, q - 640):q + 165]
        pos = list(zip([r for r, _ in at], T.map_positions(n, m, [x for _, x in at])))
    return (p, part), runs, pos, before


def scan():
    d = released(); g = {k: list(zip(x.index, x.snippet_char_start, x.snippet_char_end, x.snippet)) for k, x in d.groupby(["pmcid", "source_part"])}
    jobs = [((p, s), g.get((p, s), [])) for p in sorted(set(d.pmcid)) for s in ("main", "si")]; runs, pos, before = {}, {}, {}
    with Pool() as pool:
        for r in pool.imap_unordered(_scan, jobs, chunksize=8):
            if r: runs[r[0]] = r[1]; pos.update({a: (r[0], q) for a, q in r[2] if q is not None}); before.update(r[3])
    (OUT / "scan.pkl").write_bytes(pickle.dumps((runs, pos, before))); print("texts", len(runs), "spans", sum(map(len, runs.values())), "records placed", len(pos), "of", len(d))


# ---- 2. opsin: which spans are names ---------------------------------------------------------------------------------------------
def opsin_spans():
    runs, _, _ = pickle.loads((OUT / "scan.pkl").read_bytes()); O = Opsin(); best = {}
    lab = re.compile(r"[\s¶]*[(\[]\s*(?:[A-Za-z]{0,4}-?)?\d{1,3}[a-zA-Z]{0,3}['′]?\s*[)\]]$")
    ok = lambda s: len(s) >= 6 and re.search(r"[a-z]{4}", s) and re.search(r"\d|yl|ate\b|acid|ine\b|ol\b|one\b|ide\b|ane\b|ene\b|al\b", s)
    cur = {x[2]: lab.sub("", x[2].strip(" .,;:¶")).strip(" .,;:¶") for v in runs.values() for x in v}; cur = {s: c for s, c in cur.items() if ok(c)}

    def cands(s):
        o = []
        for r in T.readings(s, 4):
            for v, tg, risky in N.variants(r):
                if (not risky or "bracket_repair" in tg) and v not in o: o.append(v)
        return o[:40]

    def attempt(m):
        C = {s: [(o, cands(o)) for o in opts] for s, opts in m.items()}; O.run(x for v in C.values() for _, c in v for x in c)
        for s, v in C.items():
            for o, c in v:
                h = next((x for x in c if O.get(x, o)), None)
                if h: best[s] = (h, O.c[h], o); break

    attempt({s: [c] for s, c in cur.items()}); left = {}
    for s, c in cur.items():                                    # no parse: drop up to four words from the ends
        tk = re.split(r"([ ¶]+)", c); n = (len(tk) + 1) // 2; o = []
        if s in best or n < 2: continue
        for a in range(min(4, n)):
            for b in range(min(4, n - a)):
                x = "".join(tk[2 * a:len(tk) - 2 * b]).strip(" .,;:¶")
                if 0 < a + b <= 4 and ok(x) and len(x) >= 8 and re.search(r"\d.*-|-.*\d|\)|yl|acid|ate", x): o.append((a + b, x))
        left[s] = [x for _, x in sorted(o, key=lambda z: (z[0], -len(z[1])))][:9]
    attempt(left); O.save(); (OUT / "best.pkl").write_bytes(pickle.dumps(best)); print("spans that parse", len(best), "of", len(cur))


# ---- 3. entries: candidates before each [α] statement, with entry-boundary features and mass evidence ---------------------------
def _entries(k, rids, runs, best, marks):
    t = T.marked(T.load(W / "txt", *k)); st = [r[0] for r in runs]; out = []
    for rid, p in rids:
        i = bisect.bisect_left(marks, p); prev = marks[i - 1] if i and p - marks[i - 1] < 6000 else max(0, p - 6000)
        nxt = min(marks[i + 1] if i + 1 < len(marks) else p + 4000, p + 3500); a = t[p:nxt]; j = bisect.bisect_left(st, p)
        nh = next((r for r in runs[j:j + 8] if r[0] > p + 15 and (r[3] or r[4]) and r[2] in best and r[1] - r[0] > 14), None)
        m = AFTER.search(a, 20); first = bool(m) and (nh is None or m.start() + p < nh[0]) and m.start() < 260; end = min(nxt, nh[0]) if nh else nxt
        lo = max(prev, p - 5000); hs = [x.end() for x in H1.finditer(t[lo:p])]; newh = bool(NEWH.search(t[lo + hs[-1]:p][60:])) if hs else False; cand = []
        for r in runs[max(0, j - 60):j][::-1]:
            if r[0] < prev - 5 or p - r[0] > 5000: break
            if r[1] > p or r[1] - r[0] < 8: continue
            head = bool(SENT.search(t[max(0, r[0] - 12):r[0]])) and bool(re.match(r"^[\s¶]*(?:\(|\[|[.:,]|¶|\d|[A-Z])", t[r[1]:r[1] + 6]) or r[2].endswith((":", ".")))
            v = best.get(r[2]); chk = E.check(v[1], E.evidence(t[r[0]:end].replace("¶", " ").replace("¬", "-"))) if v else "noparse"
            cand.append(dict(dist=p - r[0], run=r[2], norm=v[0] if v else None, smi=v[1] if v else None, key=info(v[1])[0] if v and info(v[1]) else None, chk=chk, lab=r[3] or r[4], nH=len(H1.findall(t[r[1]:p])), head=head, newh=newh, pair=bool(PAIR.search(t[max(0, r[0] - 12):r[0]]))))
        last = bool(hs) and not newh; w = (max(prev, p - 3500), min(end, p + 350)) if last else (p, end)
        ev = E.evidence(t[w[0]:w[1]].replace("¶", " ").replace("¬", "-")); out.append((rid, first, cand, ev))
    return out


def entries():
    runs, pos, _ = pickle.loads((OUT / "scan.pkl").read_bytes()); best = pickle.loads((OUT / "best.pkl").read_bytes()); J = collections.defaultdict(list)
    for r, (k, p) in pos.items(): J[k].append((r, p))
    args = [(k, v, runs[k], {x[2]: best[x[2]] for x in runs[k] if x[2] in best}, sorted({p for _, p in v})) for k, v in J.items()]
    with Pool() as pool: R = [x for y in pool.starmap(_entries, args, chunksize=8) for x in y]
    (OUT / "entries.pkl").write_bytes(pickle.dumps({r: (f, c, e) for r, f, c, e in R})); print("entries", len(R))


def pick_verified(first, cand, label):
    """Nearest parsed name in the same entry with matching mass evidence. Returns (candidate, reason)."""
    L = norm(label); m = []
    for i, c in enumerate(cand):
        if c["nH"] > 1: break
        if c["nH"] == 1 and first and (c["newh"] or any(z["nH"] == 0 and (z["head"] or z["lab"]) and len(z["run"]) > 12 for z in cand[:i])): break
        if c["chk"] == "match": m.append((i, c))
    if not m: return None, "no_match"
    if L:
        s = [x for x in m if norm(x[1]["lab"]) == L]
        if s: m = s
        elif norm(m[0][1]["lab"]): return None, "label_conflict"
    if len({c["key"] for _, c in m}) > 1: return None, "ambiguous"
    i, c = m[0]
    if c["pair"] and not (L and norm(c["lab"]) == L): return None, "paired_heading"
    if any(x["head"] and x["lab"] and x["key"] != c["key"] and len(x["run"]) > 14 for x in cand[:i]): return None, "nearer_heading"
    return c, "ok"


def pick_unverified(first, cand, label):
    """Adjacent labelled heading, only where the entry prints no mass data at all."""
    L = norm(label); first = first and any(c["newh"] or (c["nH"] == 0 and (c["head"] or c["lab"]) and len(c["run"]) > 12) for c in cand); lim = 0 if first else 1
    if any(c["chk"] in ("match", "mismatch") for c in cand if c["nH"] <= lim): return None
    for c in cand:
        if c["nH"] > lim: return None
        if c["chk"] == "noparse":
            if (c["lab"] or c["head"]) and len(c["run"]) > 16: return None
            continue
        if (not c["lab"] and not (c["head"] and c["dist"] < 400)) or len(c["norm"]) < 14: continue
        return None if c["pair"] or L and norm(c["lab"]) and norm(c["lab"]) != L else c
    return None


# ---- 4. recover: all modules, conflicts dropped, tiers --------------------------------------------------------------------------
class Recovery:
    def __init__(self):
        self.d = released(); self.R = pickle.loads((OUT / "entries.pkl").read_bytes()); runs, _, self.before = pickle.loads((OUT / "scan.pkl").read_bytes())
        best = pickle.loads((OUT / "best.pkl").read_bytes()); self.O = Opsin(); self.labels = collections.defaultdict(lambda: collections.defaultdict(dict))
        for (p, _), v in runs.items():
            for s, e, x, la, lb in v:
                if (la or lb) and x in best and len(best[x][0]) >= 12 and info(best[x][1]): self.labels[p][norm(la or lb)].setdefault(info(best[x][1])[0], best[x])
        n = self.d.compound_name.dropna().unique(); self.V = {x: N.variants(x) for x in n}; self.O.run(v[0] for x in self.V.values() for v in x)
        self.U = {x: [(v, t, q) for v, t, _ in self.V[x] for q in [N.unlocanted_stereo(v)] if q] for x in n}; self.O.run(q[0] for x in self.U.values() for _, _, q in x)
        self.O.save(); self.hits = self._databases()

    def _databases(self):
        if not (W / "np.duckdb").exists(): return {}
        import lookup as L
        self.L = L; F = {n: [(f, L.key(f)) for f in L.name_forms(n)] for n in self.d.compound_name[self.d.tier != "A"].dropna().unique()}
        a, b = L.by_name({k for v in F.values() for _, k in v if len(k) >= 6}, W / "np.duckdb", W / "syn.duckdb"); H = collections.defaultdict(list)
        b = b.merge(L.cid_smiles(b.id, W / "bulk/CID-SMILES.gz"), left_on="id", right_on="cid", how="left")
        for x in a.itertuples(index=False): H[x.key].append((x.src, x.smiles))
        for x in b.itertuples(index=False): H[x.key].append(("pubchem", x.smiles))
        self.forms = F; return H

    def name_repair(self, name, ev):
        o = [(v, t, r, s) for v, t, r in self.V[name] for s in [self.O.get(v, name)] if s]
        for v, t, q in self.U[name]:
            s = self.O.get(q[0], name); s = N.apply_uniform(s, q[1], q[2]) if s else None
            if s: o.append((v, t + ("uniform_RS",), False, s))
        c = [(x, E.check(x[3], ev)) for x in o]; m = next((x for x, k in c if k == "match"), None)
        if m: return "V1", m
        if not c or all(k == "mismatch" for _, k in c): return None, None
        x = next((x for x, _ in c if not x[2]), None); return ("V2", x) if x else (None, None)

    def by_label(self, pmcid, label, ev):
        m = self.labels[pmcid].get(norm(label)) if norm(label) else None
        if not m: return None, None
        ck = {k: E.check(v[1], ev) for k, v in m.items()}; mt = [k for k in ck if ck[k] == "match"]
        if len(mt) == 1: return "V1", m[mt[0]]
        return ("V2", next(iter(m.values()))) if not mt and not (ev["formulas"] or ev["mz"]) and len(m) == 1 else (None, None)

    def database(self, name, ev):
        C = {}
        for f, k in self.forms.get(name, []):
            if re.fullmatch(r"(?:[A-Z][a-z]?\d*){3,}[+-]?", f.strip("() ")): continue
            for src, s in self.hits.get(k, []):
                if info(s) and E.check(s, ev) == "match": C.setdefault(info(s)[0], []).append((src, s, f))
        full = {k: v for k, v in C.items() if info(v[0][1])[2] == 0 and info(v[0][1])[1] > 0}
        if len({k[:14] for k in C}) != 1: return None, None
        flat = len(full) != 1 or all(_own_locants(z[2]) for z in next(iter(full.values())))
        v = next(iter((full or C).values())); return "skeleton" if flat else "V1", (v[0][2], v[0][1], "+".join(sorted({z[0] for z in v})))

    def proposals(self, r):
        first, cand, ev = self.R.get(r, (False, [], {"formulas": [], "mz": []})); name, lab = self.d.compound_name[r], self.d.compound_label[r]; o = []
        if isinstance(name, str):
            c, x = self.name_repair(name, ev)
            if c: o.append(("name_repair", c, x[3], x[0], "+".join(x[1])))
        c, _ = pick_verified(first, cand, lab); k = "V1"
        if not c: c, k = pick_unverified(first, cand, lab), "V2"
        if c: o.append(("text_heading", k, c["smi"], c["norm"], ""))
        own = not isinstance(lab, str) and [m.group(1) for m in PROD.finditer(self.before.get(r, ""))][-1:]
        c, x = self.by_label(self.d.pmcid[r], own[0] if own else lab, ev)
        if c == "V1" or (c and not own): o.append(("text_label", c, x[1], x[0], str(own[0] if own else lab)))
        if isinstance(name, str):
            for q in (name, N.base(name)[0], N.OPT_SIGN.sub("", N.ascii_(name))):
                z = P.parse(q) or P.parse(re.sub(r"\s*\([^()]*\)$", "", q))
                if z:
                    k = E.check(z[0], ev)
                    if k in ("match", "none"): o.append(("peptide", "V1" if k == "match" else "V2", z[0], name, "implied_L" if z[2] else ""))
                    break
            if self.hits:
                c, x = self.database(name, ev)
                if c: o.append(("np_name_db", c, x[1], x[0], x[2]))
        return [z for z in o if info(z[2])]


def _own_locants(name):
    """A systematic name without descriptors: a database must not add stereo that the printed name lacks."""
    return bool(re.search(r"\d['′]*[a-g]?-|\d,\d|yl\b.*(?:one|ol|ate|acid|ane|ene|ine|amide)$", name)) and not re.search(r"\d*[a-g]?'*[RS](?![a-z])[,)]|[αβ]|epi|ent-|\bL-|\bD-|allo|cis|trans|threo|erythro|[DL]-", name)


def tier(rec, literature):
    i = info(rec["smiles"]); m = Chem.MolFromSmiles(rec["smiles"]); q = Chem.GetFormalCharge(m); n = rec["name"]
    if literature: return "literature_value"
    if rec["cls"] == "skeleton": return "skeleton_only"
    if N.has_relative(n): return "relative_or_racemic"
    if "." in rec["smiles"] and not SALT.search(n): return "mixture"
    if q < 0 or q and not re.search(r"ium\b|ium[- ]|ylium", n): return "unexplained_charge"  # an anion without counter-ion is a misread ester or acid
    if m.HasSubstructMatch(GEM) and not re.search("hydrate|gem", n): return "gem_diol"
    if isinstance(rec.get("cxsmiles"), str) and i[2] == 0: return ("A_axial_verified" if rec["cls"] == "V1" else "A_axial_release_rule") if axial.roundtrip(n, rec["cxsmiles"]) else "axis_unconfirmed"
    if rec.get("axis_lost") is True or re.search(r"\(\s*(?:R_?a|S_?a|aR|aS|Rax|Sax)\b", n): return "axis_unconfirmed"
    if i[1] == 0: return "no_stereocentre"
    if i[2]: return "stereo_incomplete"
    return "A_verified" if rec["cls"] == "V1" else "A_release_rule"


def recover():
    X = Recovery(); pri = {"name_repair": 0, "text_heading": 1, "text_label": 2, "peptide": 3, "np_name_db": 5}; rows = []
    for r in X.d.index[X.d.smiles.isna()]:
        o = X.proposals(r)
        if not o: rows.append(dict(record_id=r, tier="none")); continue
        b = min(o, key=lambda z: (z[1] != "V1", pri[z[0]])); ks = {info(z[2])[0] for z in o if z[1] == "V1"}
        rows.append(dict(record_id=r, module=b[0], cls=b[1], smiles=info(b[2])[3], inchikey=info(b[2])[0], name=b[3], detail=b[4], n_modules=len({z[0] for z in o if z[1] == "V1"}), conflict=len(ks) > 1))
    F = pd.DataFrame(rows).set_index("record_id"); t = F[F.module.isin(["name_repair", "text_heading", "text_label"])]; nm = sorted(set(t.name)); ext = dict(zip(nm, axial.extended(nm, str(W / "opsin.jar")))); ax = {n: axial.axis(e) for n, e in ext.items()}
    F["cxsmiles"] = [ax[n][0] if m in ("name_repair", "text_heading", "text_label") and ax.get(n) else None for n, m in zip(F.name, F.module)]
    F["axis_lost"] = [isinstance(n, str) and axial.flagged(ext.get(n)) and not ax.get(n) for n in F.name]
    F["tier"] = ["none" if not isinstance(x.smiles, str) else "conflict" if x.conflict == True else tier(x._asdict(), X.d.tier[x.Index] == "X") for x in F.itertuples()]
    F.to_parquet(OUT / "recovered.parquet"); print(F.tier.value_counts().to_string())


# ---- 5. report: yields and blind tests on released Tier A -----------------------------------------------------------------------
def report():
    X = Recovery(); d, F = X.d, pd.read_parquet(OUT / "recovered.parquet"); A = d[d.tier == "A"]; g = collections.defaultdict(collections.Counter)
    for r in A.index:                                           # the released structure is hidden from the rules and only used for scoring
        first, cand, ev = X.R.get(r, (False, [], {"formulas": [], "mz": []}))
        c, _ = pick_verified(first, cand, d.compound_label[r]); res = {"text_heading V1": c and c["smi"]}
        if not c: c = pick_unverified(first, cand, d.compound_label[r]); res["text_heading V2"] = c and c["smi"]
        k, x = X.by_label(d.pmcid[r], d.compound_label[r], ev); res[f"text_label {k}"] = x and x[1]
        for m, s in res.items():
            if s and info(s): g[m]["n"] += 1; g[m]["exact"] += info(s)[0] == A.inchikey[r]; g[m]["skeleton"] += info(s)[0][:14] == A.inchikey[r][:14]
    v = F[F.tier == "A_verified"]; grp = d.compound_name.notna().map({True: "named", False: ""}).where(d.compound_name.notna(), d.compound_label.notna().map({True: "label_only", False: "neither"}))
    out = {"released": {"records": len(d), "with_structure": int(d.smiles.notna().sum()), "tier_A": len(A), "tier_A_structures": int(A.inchikey.nunique()), "unresolved": int(d.smiles.isna().sum()), "unresolved_by_group": grp[d.smiles.isna()].value_counts().to_dict()},
           "recovered_by_tier": F.tier.value_counts().to_dict(), "A_verified_by_module": v.module.value_counts().to_dict(), "A_verified_by_group": grp[v.index].value_counts().to_dict(),
           "A_verified_structures": int(v.inchikey.nunique()), "A_verified_structures_new_to_tier_A": len(set(v.inchikey) - set(A.inchikey)), "blind_test_on_released_tier_A": {k: dict(c) for k, c in g.items()}}
    (OUT / "results_core.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))


# ---- 6. recheck: records that have a structure but are not Tier A, and what is left of the unresolved ones -------------------------
def bucket(x):
    if x.literature_value or x.tier == "X": return "1 literature value"
    if x.racemic_or_relative_name: return "2 racemic or relative name"
    if x.n_unassigned_stereocentres > 0: return "3 unassigned stereocentre"
    if x.n_stereocentres == 0: return "4 no tetrahedral stereocentre"
    if x.hrms_formula_check == "mismatch": return "5 HRMS formula mismatch"
    if x.cip_check == "mismatch": return "6 CIP mismatch"
    if x.structure_source == "pubchem" and x.hrms_formula_check != "match": return "7 PubChem name without formula match"
    return "8 opposite signs for one structure" if "opposite" in str(x.flag) else "9 other"


def recheck():
    X = Recovery(); d = X.d; F = pd.read_parquet(OUT / "recovered.parquet"); z = d[d.smiles.notna() & (d.tier != "A")]; b = z.apply(bucket, axis=1); res = collections.defaultdict(collections.Counter); rows = []
    for r in z.index:
        k = b[r]; res[k]["records"] += 1; first, cand, ev = X.R.get(r, (False, [], {"formulas": [], "mz": []})); i = info(z.smiles[r]); new = why = None
        c, _ = pick_verified(first, cand, z.compound_label[r])
        if k[0] in "57":
            if E.check(z.smiles[r], ev) == "match" and (not c or c["key"] == i[0]): new, why = i, "mass data of the full entry match"
            elif c and c["key"] != i[0] and info(c["smi"])[1] and not info(c["smi"])[2]: new, why = info(c["smi"]), "replaced by the entry heading"
        elif k[0] == "3":
            alt = [c["smi"]] if c else []; m, x = X.by_label(z.pmcid[r], z.compound_label[r], ev); alt += [x[1]] if m == "V1" else []; m, x = X.database(z.compound_name[r], ev) if X.hits and z.compound_name[r] in X.forms else (None, None); alt += [x[1]] if m == "V1" else []
            new = next((q for q in map(info, alt) if q[0][:14] == i[0][:14] and q[1] and not q[2]), None); why = "full stereo printed elsewhere"
        if new: res[k][why] += 1; rows.append(dict(record_id=r, bucket=k, change=why, smiles=new[3], inchikey=new[0]))
    pd.DataFrame(rows).to_parquet(OUT / "recheck.parquet"); un = d.index[d.smiles.isna()]; g = {"named": 0, "label_only": 0, "neither": 0}; left = collections.defaultdict(lambda: dict(g)); pool = 0
    for r in un:
        grp = "named" if isinstance(d.compound_name[r], str) else "label_only" if isinstance(d.compound_label[r], str) else "neither"; t = F.tier[r]; c = X.R.get(r)
        w = "1 verified, stereo complete" if t in ("A_verified", "A_axial_verified") else "2 structure below Tier A grade" if t not in ("none", "conflict", "literature_value") else "3 literature value" if d.tier[r] == "X" else "7 text not available" if not c else \
            "4 parsed names nearby, mass data disagree or are ambiguous or absent" if any(x["smi"] for x in c[1]) else "5 name-like span that does not parse" if c[1] else "6 no systematic name in the entry"
        left[w][grp] += 1; pool += w[0] in "456" and bool(c[2]["formulas"])
    o = {"resolved_not_tier_A": {k: dict(v) for k, v in sorted(res.items())}, "recovered_to_tier_A": len(rows), "unresolved_after_recovery": dict(sorted(left.items())), "unresolved_with_a_printed_formula": pool}
    (OUT / "results_recheck.json").write_text(json.dumps(o, indent=1)); print(json.dumps(o, indent=1))


STAGES = {"scan": scan, "opsin": opsin_spans, "entries": entries, "recover": recover, "report": report, "recheck": recheck}
if __name__ == "__main__":
    if len(sys.argv) < 2: sys.exit(__doc__)
    OUT.mkdir(parents=True, exist_ok=True)
    for s in sys.argv[2:] or list(STAGES): print("==", s, flush=True); STAGES[s]()
