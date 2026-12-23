"""Mutually exclusive failure classes for the named but unresolved ORexp records.

  python taxonomy.py WORK_DIR        after prototype_recovery.py

"Trivial" is decided by vocabulary, not by eye: a word counts as trivial if at least four of its letters cannot be covered by
OPSIN's own tokens and the word is not seen three times among names OPSIN did resolve. Classes are tested in a fixed order; the
first that applies is the class of the record."""
import collections, json, random, re, zipfile

import pandas as pd
import names as N, peptides as P, prototype_recovery as R

d = R.released(); ns = d[d.smiles.isna() & d.compound_name.notna()]
voc=set()
_z=zipfile.ZipFile(R.W/'opsin.jar')
for f in [x for x in _z.namelist() if re.search(r'opsin/resources/[^/]+\.xml$',x)]:
    for t in re.findall(r'<token[^>]*>([^<]+)</token>',_z.read(f).decode('utf-8')):
        for x in t.split('|'):
            x=re.sub(r'[^a-z]','',x.lower())
            if x: voc.add(x)
voc|={'yl','oxy','o','a','e','y','ol','one','an','en','in','n','di','tri','tetra','acid','ester','tert','sec','iso','boc','tbs','fmoc','cbz','ylidene','oate','ate','ic','oic','al','amide','amine','sodium','salt','hydro','and'}
S3={'but','hex','oct','non','dec','oxy','oxo','bis','tri','eth','aza','oxa','thi','bor','azo','ole','ine','ane','ene','yne','ate','ide','ose','ium','nor','fur','pyr','tos','mes','ure','ino','ido','ono','oyl','one','dio','ylo','osy','sec','iso','boc','ter','tbs','and','cis','pent'}
S2={'yl','ol','an','en','in','ic','di','al','on','oy','io'}
voc={v for v in voc if len(v)>=4 or v in S3 or v in S2 or v in 'oaeyn'}
mx=max(map(len,voc))
def uncovered(w):
    """Longest chunk of a word that no sequence of OPSIN tokens covers."""
    n=len(w); best=[None]*(n+1); best[0]=(0,0,0)   # total uncovered, current run, max run
    for i in range(n):
        if best[i] is None: continue
        t,run,m=best[i]
        for L in range(1,min(mx,n-i)+1):
            if w[i:i+L] in voc:
                c=(t,0,m)
                if best[i+L] is None or c<best[i+L]: best[i+L]=c
        c=(t+1,run+1,max(m,run+1))
        if best[i+1] is None or c<best[i+1]: best[i+1]=c
    return best[n]
CORP=collections.Counter(x for n in d[(d.structure_source=='opsin')].compound_name for x in set(re.findall(r'[a-z]{4,}',N.ascii_(n).lower()))); CORP={k for k,v in CORP.items() if v>=3}
def stem(name):
    w=[x for x in re.findall(r'[a-z]{4,}',N.ascii_(name).lower()) if x not in CORP]; u=[(uncovered(x)[0],x) for x in w]
    return max(u,default=(0,''))
AA=re.compile(r'(?<![A-Za-z])(?:'+P.RES+r')(?![a-z])')
PROSE=re.compile(r'\b(?:HRESIMS|HRMS|NMR|spectr|was|were|data|yield|mixture|obtained|synthesis|comparison|scheme|table|fraction|general|procedure|analysis|respectively|reaction|crystals?|powder|solution|using|from|chromatogra)',re.I)
GENERIC=re.compile(r'^\W*(?:the\s+)?(?:title\s+)?(?:compound|product|intermediate|isomer|diastereomer|enantiomer|alcohol|acid|ester|amine|amide|ketone|aldehyde|lactone|lactam|ether|diol|glycoside|peptide|dimer|derivative|catalyst|ligand)s?\b[\s\dA-Za-z()\-,.]{0,12}$',re.I)
def cat(r,n):
    a=N.ascii_(n); b,tg=N.base(n); o,c=a.count('(')+a.count('['),a.count(')')+a.count(']'); loc=len(re.findall(r'\d',a))
    u,w=stem(b)
    if GENERIC.match(a) or (PROSE.search(a) and u>=0 and not re.search(r'\d-[a-z]',a)): return 'H prose, generic class word or spectral text captured as a name'
    aa=AA.findall(a)
    if (len(aa)>=2 or (aa and re.search(r'[Cc]yclo|Boc|Fmoc|Cbz|-O[MEBt]',a))) and u<9: return 'C peptide / amino-acid shorthand'
    if N.PG_RX.search(re.sub(r'\b(?:Me|Et|Ph|Ac)\b','',a)) or re.search(r'(?<![A-Za-z])O(?:TBS|TBDPS|TIPS|TES|TMS|MOM|PMB|Bn|Bz|Ac|Piv|Ts|Tf)(?![a-z])|protected',a): return 'E protecting-group / semi-systematic shorthand'
    if (u>=4 and loc<2 and not re.search(r'\d-|\)-[a-z]',b)) or re.match(r"^(?:\(?[+\-]\)?-)?(?:[a-z]+-)?[A-Z]?[a-z]+(?:\s[a-z]+)?\s(?:[A-Z]{1,2}\d{0,2}[a-z]?|[IVX]+[a-z]?)$",b): return 'D1 trivial or natural-product name'
    if any(t.startswith('trail') or t in('lead_junk',) for t in tg): 
        if u<4: return 'A trailing alias / label / salt / heading text on a systematic name'
    if u>=4: return 'D2 systematic derivative of a natural-product or trivial parent OPSIN lacks'
    if o!=c or re.search(r'[-,(\[]$',a) or re.search(r'\[\d[\d,\']*-[a-z]\]?$|^(?![pomntsidl]-)[a-z]{1,2}-',a): return 'F truncated or unbalanced name'
    if N.has_relative(a): return 'I1 relative / racemic / mixture descriptors'
    if [t for t in tg if t in('spacing','locant_format','dropped_hyphen','dl_case','ester_hyphen','word_typo')] or re.search(r'[a-z] [a-z]{2,}(?:yl|oxy)\b|\d [a-z]',a): return 'B PDF / OCR / spacing / hyphen damage in a systematic name'
    if re.search(r"\(\s*(?:R_?a|S_?a|aR|aS|Rax|Sax|M|P|Rp|Sp)\b|bi(?:naph|phen)|phan(?:e|-)|helic|indol-1-yl|isoquinolin",a): return 'G axial / planar chirality or phane nomenclature'
    if loc==0 and u<5 and not re.search(r'yl|ate\b|acid|one\b|ol\b|ine\b',b): return 'D1 trivial or natural-product name'
    return 'I2 clean systematic name OPSIN rejects (locant, valence or stereo error)'


if __name__ == "__main__":
    s = pd.Series({r: cat(r, n) for r, n in ns.compound_name.items()}); F = pd.read_parquet(R.OUT / "recovered.parquet").tier.reindex(s.index); rng = random.Random(12)
    o = {c: {"records": int((s == c).sum()), "percent": round(100 * float((s == c).mean()), 1), "verified_tier_A": int(F[s == c].isin(["A_verified", "A_axial_verified"]).sum()), "any_structure": int((~F[s == c].isin(["none", "conflict"])).sum()),
             "examples": [ns.compound_name[r][:160] for r in rng.sample(sorted(s.index[s == c]), min(8, int((s == c).sum())))]} for c in sorted(s.unique())}
    assert sum(x["records"] for x in o.values()) == len(ns)
    (R.OUT / "results_taxonomy.json").write_text(json.dumps(o, indent=1, ensure_ascii=False)); print(json.dumps({k: {a: b for a, b in v.items() if a != "examples"} for k, v in o.items()}, indent=1))
