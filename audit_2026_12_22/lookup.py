"""Offline name / DOI lookup in PubChem synonyms, COCONUT and NPAtlas (bulk files, no API)."""
import re, json
from pathlib import Path
import duckdb, pandas as pd
from names import ascii_, OPT_SIGN, LEAD, TRAIL

GR = {"α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta", "ε": "epsilon", "ω": "omega", "ζ": "zeta", "η": "eta", "θ": "theta", "κ": "kappa", "λ": "lambda", "ψ": "psi"}
ROMAN = {"Ⅰ": "I", "Ⅱ": "II", "Ⅲ": "III", "Ⅳ": "IV", "Ⅴ": "V"}


def key(name):
    n = ascii_(name)
    for a, b in ROMAN.items(): n = n.replace(a, b)
    n = n.lower()
    for a, b in GR.items(): n = n.replace(a, b)
    return re.sub(r"[^a-z0-9]", "", n)


def name_forms(name):
    """Trivial-name candidates: as written, without optical sign, label, alias clause; both sides of 'X or Y' / 'X (Y)'."""
    n = ascii_(name); out = [n]
    def add(x):
        x = x.strip(" .,;:-")
        if len(x) >= 4 and x not in out: out.append(x)
    x = LEAD.sub("", n); add(x)
    y = OPT_SIGN.sub("", x); add(y)
    for tag, rx in TRAIL:
        if tag in ("trail_salt",): continue
        y = rx.sub("", y).strip(" .,;:"); add(y)
    add(OPT_SIGN.sub("", y))
    for m in re.finditer(r"\s(?:or|also (?:known|named|called)(?: as)?|named|namely|=)\s+(\S.*)$", n): add(re.sub(r"\s*[\(\[].*$", "", m.group(1)))
    m = re.match(r"^(.{4,}?)\s*\(([A-Za-z][^()]{4,60})\)\s*$", y)
    if m: add(m.group(1)); add(m.group(2))
    return out


def build_synonyms(gz, out):
    """Index PubChem CID-Synonym-filtered by normalised name (vendor codes dropped)."""
    e = "lower(name)"
    for a, b in GR.items(): e = f"replace({e},'{a}','{b}')"
    c = duckdb.connect(str(out)); c.execute("SET memory_limit='5GB'; SET preserve_insertion_order=false")
    c.execute(f"""CREATE OR REPLACE TABLE syn AS SELECT cid, key, name FROM (SELECT cid, name, regexp_replace({e},'[^a-z0-9]','','g') AS key
      FROM read_csv('{gz}',delim='\t',header=false,quote='',escape='',columns={{'cid':'BIGINT','name':'VARCHAR'}},ignore_errors=true,max_line_size=2000000))
      WHERE length(key) BETWEEN 4 AND 250 AND NOT regexp_matches(name,'^(CHEMBL|SCHEMBL|DTXSID|AKOS|MFCD|ZINC|BDBM|MolPort|CID|NS[0-9]|Q[0-9]|EN300|SMR|MLS|STK|STL|BRD|HMS|AK-|FT-|CS-|DB-|A[0-9]{{5}})')""")
    c.close()


def build(bulk, out):
    c = duckdb.connect(str(out))
    n = pd.read_csv(Path(bulk) / "NPAtlas_download.tsv", sep="\t", low_memory=False)
    n = pd.DataFrame({"src": "npatlas", "id": n.npaid, "name": n.compound_name, "smiles": n.compound_smiles, "inchikey": n.compound_inchikey, "formula": n.compound_molecular_formula, "dois": n.original_reference_doi.fillna("")})
    f = next((Path(bulk) / "coco").glob("*.csv"))
    k = pd.read_csv(f, usecols=["identifier", "canonical_smiles", "standard_inchi_key", "name", "molecular_formula", "dois", "synonyms"], low_memory=False)
    k = pd.DataFrame({"src": "coconut", "id": k.identifier, "name": k.name.fillna(""), "smiles": k.canonical_smiles, "inchikey": k.standard_inchi_key, "formula": k.molecular_formula, "dois": k.dois.fillna(""), "syn": k.synonyms.fillna("")})
    a = pd.concat([n.assign(syn=""), k], ignore_index=True)
    rows, dr = [], []
    for i, (nm, sy, do) in enumerate(zip(a.name, a.syn, a.dois)):
        for s in {nm, *str(sy).split("|")}:
            if isinstance(s, str) and len(s) > 3: rows.append((i, key(s)))
        for x in str(do).split("|"):
            x = x.strip().lower().replace("https://doi.org/", "")
            if x.startswith("10."): dr.append((i, x))
    a["i"] = range(len(a)); a = a.drop(columns=["syn", "dois"])
    nk = pd.DataFrame(rows, columns=["i", "key"]); nk = nk[nk.key.str.len() >= 4]; dd = pd.DataFrame(dr, columns=["i", "doi"])
    for t, x in (("cmp", a), ("nkey", nk), ("ndoi", dd)): c.execute(f"CREATE OR REPLACE TABLE {t} AS SELECT * FROM x")
    print({t: c.execute(f"select count(*) from {t}").fetchone()[0] for t in ("cmp", "nkey", "ndoi")}); c.close()


def by_name(keys, np_db, pc_db):
    """key -> list of (src, id, smiles, inchikey, matched name). PubChem SMILES are filled by `cid_smiles`."""
    q = pd.DataFrame({"key": sorted(set(keys))})
    c = duckdb.connect(str(np_db), read_only=True)
    r1 = c.execute("SELECT q.key, c.src, c.id, c.smiles, c.inchikey, c.name FROM q JOIN nkey n USING(key) JOIN cmp c USING(i)").df(); c.close()
    c = duckdb.connect(str(pc_db), read_only=True)
    r2 = c.execute("SELECT q.key, 'pubchem' AS src, s.cid AS id, s.name FROM q JOIN syn s USING(key)").df(); c.close()
    return r1.drop_duplicates(["key", "src", "id"]), r2.drop_duplicates(["key", "id"])


def cid_smiles(cids, gz):
    q = pd.DataFrame({"cid": sorted({int(x) for x in cids})})
    c = duckdb.connect(); c.execute("SET memory_limit='4GB'")
    return c.execute(f"SELECT q.cid, s.smiles FROM read_csv('{gz}',delim='\t',header=false,quote='',escape='',columns={{'cid':'BIGINT','smiles':'VARCHAR'}}) s JOIN q USING(cid)").df()

