"""Scan article text for chemical-name spans and place every record in the same coordinates.

The released pipeline deletes a line-end hyphen ("2-\\nmethyl" -> "2methyl", "tert-\\nbutyl" -> "tertbutyl"). Here line ends are
kept as markers: '¬' = hyphen at a line end, '¶' = line end; both readings are generated later and OPSIN decides."""
import gzip, importlib.util, re
from pathlib import Path
import numpy as np

_s = importlib.util.spec_from_file_location("rw", Path(__file__).resolve().parents[1] / "scripts" / "rebuild_withheld.py")
rw = importlib.util.module_from_spec(_s); _s.loader.exec_module(rw)
SOFT, NL = "¬", "¶"


def marked(raw):
    t = re.sub("[\uf000-\uf0ff]", lambda m: rw.PUA.get(ord(m.group(0)), " "), raw)
    for d in rw.DASHES: t = t.replace(d, "-")
    for s in rw.SPACES: t = t.replace(s, " ")
    t = t.replace("\r\n", "\n").replace("\r", "\n").replace("\x0c", "\n").replace(SOFT, "-").replace(NL, " ")
    t = re.sub(r"(?<=[\w)\]'’′,])-[ \t]*\n\s*(?=[\w(\[])", SOFT, t)
    t = re.sub(r"[ \t]*\n\s*", NL, t)
    return re.sub(r"[ \t]{2,}", " ", t)


_DROP = set(" \t\n\r\x0b\x0c-" + SOFT + NL + "".join(rw.DASHES) + "".join(rw.SPACES))


def squeeze(t):
    keep = np.fromiter((c not in _DROP and not c.isspace() for c in t), dtype=bool, count=len(t))
    idx = np.nonzero(keep)[0]
    return idx


def map_positions(norm, mark, pos):
    """Positions in the released normalized text -> positions in the marked text."""
    a, b = squeeze(norm), squeeze(mark)
    if len(a) == 0 or len(b) == 0: return [None] * len(pos)
    out = []
    same = len(a) == len(b)
    na = "".join(norm[i] for i in a); nb = "".join(mark[i] for i in b) if not same or True else None
    for p in pos:
        k = int(np.searchsorted(a, p))
        if na[k:k + 25] == nb[k:k + 25]: out.append(int(b[min(k, len(b) - 1)])); continue
        q = na[k:k + 30]; i = nb.find(q, max(0, k - 5000))
        out.append(int(b[i]) if i >= 0 else None)
    return out


STOP = set("""a an the of to in on at by for from with and or was were is are be been as this that these those which gave give given gives afforded afford affords yielded yielding yield yields provided provide provides obtained obtain
prepared prepare synthesis synthesized synthesised preparation compound compounds product products according following followed using used general procedure method solution mixture stirred added dissolved then after before under
over into solid oil white yellow colorless colourless crystals powder foam syrup amorphous mg g ml mmol equiv eq mol h min data characterization characterisation spectrum spectra nmr hrms ms esi ir mp rf anal calcd calculated found cm
table figure scheme entry step reaction residue crude purified purification column chromatography silica gel hexane hexanes etoac dcm meoh etoh thf dmf dmso cdcl3 cd3od we it its he she they not no yes isolated title known desired
corresponding pure mass optical rotation see ref reference literature lit reported same also both each other than when where while so but if only starting material treatment treated respectively
""".split())
SUF = re.compile(r"(?:yl|oxy|ane|ene|yne|diene|triene|ine|one|dione|ol|diol|triol|ate|ide|amide|amine|imine|al|ole|oate|acid|ester|idene|oside|ose|lactone|aldehyde|nitrile|urea|phosphate|phosphonate|phosphine|silane|ether|thiol|sulfone|sulfoxide|oxime|azide|chloride|bromide|iodide|triflate|borate|carbamate|benzoate|acetate|hydrochloride|salt|furan|pyran|indole|quinoline|purine|uridine|adenosine|cytidine|guanosine|thymidine|in|en|an|on|diazene|oxide)['\"]?[)\]}'.,;:]*$", re.I)
LOC = re.compile(r"\d['′’]*[a-g]?-|-\d|\)-|-\(|\]-|\][a-z]|\d,\d|[NOSCP]-|^\(?\d*[RSEZ](?:,\d*[a-g]?'?[RSEZ])*\)|[αβ]-|-[DLdl]-|^\(?[+\-±]?\)?-?\(?\d|tert|bis\(|tris\(|\[\d")
FRAG = re.compile(r"^[(\[{]*[A-Za-z\d'′’,.()\[\]{}+\-–:→αβγδ¬*±>]+[)\]}]*[,.;:]*$")
LABEL_AFTER = re.compile(r"^[\s¶,.:;-]{0,3}(?:\(|\[)?\s*(?:compound[s]?\s+)?((?:(?:ent|epi|rac|iso|syn|anti|cis|trans|[RS]|\([RS]\)|\([+\-±]\)|[DL])-)?(?:[A-Z]{1,3}-?)?\d{1,3}[a-zA-Z]{0,3}['′]?(?:-?[A-Zα-δ]\b)?)\s*(?:\)|\])?[\s¶]*(?=[.,:;(\[]|$|[A-Z\d]|as\b|was\b|\()")
LABEL_BEFORE = re.compile(r"(?:^|[\s¶(])(?:compound\s+)?((?:(?:ent|epi|rac|iso|[RS]|\([RS]\)|\([+\-±]\))-)?(?:[A-Z]{1,2}-?)?\d{1,3}[a-zA-Z]{0,2}['′]?)\s*[).:,\-]*[\s¶]+$")


# a stereodescriptor group printed with inner spaces, "(R, E)-..." or "(3a R, 4 S)-...", is one token
TOKEN = re.compile(r"\((?>\s?(?:\d{1,2}[a-g]?['′’]*)?\s?(?:[RS][ap]|a[RS]|[RSEZMP])\*?\s?[,;]?[\s¶]?){1,24}\)[^\s¶]*|[^\s¶]+")


def _chem(tok):
    w = tok.strip(".,;:()[]{}").lower()
    if not w or w in STOP or not FRAG.match(tok): return 0
    if re.fullmatch(r"[\d.,()\-+%]+", tok): return 0
    if LOC.search(tok) and re.search(r"[A-Za-zα-δ]", tok): return 2 if re.search(r"[a-z]{3}", tok) else 1
    if SUF.search(tok) and len(w) > 3: return 1
    if re.search(r"[a-z]{2,}[(\[]|[)\]][a-z]{2,}", tok): return 1
    return 0


def runs(t, minlen=9, maxlen=420):
    """Chemical-name spans: maximal runs of name-like tokens; a line break inside a name keeps the run going."""
    toks = [(m.start(), m.end()) for m in TOKEN.finditer(t)]
    out, i, n = [], 0, len(toks)
    while i < n:
        c = _chem(t[toks[i][0]:toks[i][1]])
        if not c: i += 1; continue
        j, strong = i, c == 2; k = i + 1; depth = 0
        while k < n and toks[k][0] - toks[i][0] < maxlen:
            s = t[toks[k][0]:toks[k][1]]; c2 = _chem(s); prev = t[toks[k - 1][0]:toks[k - 1][1]]
            txt = t[toks[i][0]:toks[k - 1][1]]; open_ = txt.count("(") + txt.count("[") > txt.count(")") + txt.count("]")
            if re.search(r"[.;:]$", prev) and not open_: break
            if c2 or ((open_ or prev.endswith(("-", ",", SOFT)) or s.startswith(("-", ",", ")", "]"))) and FRAG.match(s) and s.strip(".,;:()[]").lower() not in STOP and len(s) < 60):
                j = k; strong |= c2 == 2; k += 1
            else: break
        a, b = toks[i][0], toks[j][1]
        if strong and b - a >= minlen: out.append((a, b, t[a:b]))
        i = j + 1
    return out


def labels(t, a, b):
    m = LABEL_AFTER.match(t[b:b + 40]); after = m.group(1) if m else None
    if after is None:
        m = re.search(r"\(\s*((?:[A-Z]{1,3}-?)?\d{1,3}[a-zA-Z]{0,3}['′]?)\s*\)[.:,;]*$", t[a:b]); after = m.group(1) if m else None
    m = LABEL_BEFORE.search(t[max(0, a - 25):a]); before = m.group(1) if m else None
    return after, before


def readings(s, limit=5):
    """Readings of a span with line-break markers resolved."""
    pos = [m for m in re.finditer("[¬¶]", s)]
    opts = []
    for m in pos:
        p, q = s[m.start() - 1:m.start()], s[m.end():m.end() + 1]
        if m.group(0) == SOFT:
            if not (p.isalpha() and p.islower()) or not q.islower(): opts.append(["-"])
            else: opts.append(["-", ""])
        else:
            opts.append([""] if p in "-,([" or q in "-,)]" else (["", " "] if (p.isalnum() or p in ")]'") else [" "]))
    amb = [i for i, o in enumerate(opts) if len(o) > 1]
    for i in amb[limit:]: opts[i] = opts[i][:1]
    res = [""]; last = 0
    for m, o in zip(pos, opts):
        seg = s[last:m.start()]; res = [r + seg + x for r in res for x in o]; last = m.end()
    return [r + s[last:] for r in res]


def load(root, pmcid, part):
    f = Path(root) / part / f"{pmcid}.txt.gz"
    return gzip.decompress(f.read_bytes()).decode("utf-8", "replace") if f.exists() else None
