"""Deterministic repair of extracted compound names before OPSIN. Every rule carries a tag so its yield and precision can
be measured separately. `variants(name)` returns [(candidate, tags, risky)]; `risky` candidates must have independent mass
evidence before they are accepted."""
import re

PRIME = str.maketrans({c: "'" for c in "′’‘ʹ´`ˊ＇ʼ‛"})
DASH = re.compile(r"[‐‑‒–—―−﹣－­]")
GREEK_WORD = {"alpha": "α", "beta": "β", "gamma": "γ", "delta": "δ"}
SUGARS = r"(?:gluco|galacto|manno|allo|altro|gulo|ido|talo|ribo|arabino|xylo|lyxo|fuco|rhamno|threo|erythro|fructo|sorbo|psico|tagato|glucos|galactos|mannos|ribos|arabin|xylos|rhamn|fucos|fructos|glucit|mannit|glucal|galactal|glucuron|galacturon|iduron|gluc|glycero|sialic|neuramin|xylal|threit|erythr|serin|alanin|valin|leucin|isoleucin|prolin|phenylalanin|tyros|trypto|cystein|methion|threonin|lysin|arginin|histid|asparag|aspart|glutam|pyroglutam|norleuc|norval|ornith|pipecol|homoserin|alanyl|valyl|leucyl|prolyl|seryl|threonyl|tyrosyl|lysyl|arginyl|glutamyl|aspartyl|cysteinyl|methionyl|histidyl|isoleucyl|tartar|lact|mal|menth|camph|fuc|rham|ara|xyl|rib|glc|gal|man|phe|ala|val|leu|ile|pro|ser|thr|tyr|trp|cys|met|lys|arg|his|asn|asp|gln|glu)"

PG = [  # abbreviation -> systematic substituent, longest first
    ("TBDPS", "tert-butyldiphenylsilyl"), ("TBDMS", "tert-butyldimethylsilyl"), ("TBS", "tert-butyldimethylsilyl"), ("TIPS", "triisopropylsilyl"),
    ("TMSE", "2-(trimethylsilyl)ethyl"), ("TES", "triethylsilyl"), ("TMS", "trimethylsilyl"), ("DMTr", "4,4'-dimethoxytrityl"), ("DMT", "4,4'-dimethoxytrityl"),
    ("MMTr", "4-methoxytrityl"), ("Fmoc", "((9H-fluoren-9-yl)methoxy)carbonyl"), ("Troc", "(2,2,2-trichloroethoxy)carbonyl"), ("Alloc", "(allyloxy)carbonyl"),
    ("Teoc", "(2-(trimethylsilyl)ethoxy)carbonyl"), ("Boc", "tert-butoxycarbonyl"), ("BOC", "tert-butoxycarbonyl"), ("Cbz", "benzyloxycarbonyl"), ("CBz", "benzyloxycarbonyl"), ("CBZ", "benzyloxycarbonyl"),
    ("MOM", "methoxymethyl"), ("MEM", "(2-methoxyethoxy)methyl"), ("SEM", "(2-(trimethylsilyl)ethoxy)methyl"), ("BOM", "(benzyloxy)methyl"), ("PMB", "4-methoxybenzyl"), ("MPM", "4-methoxybenzyl"),
    ("PMP", "4-methoxyphenyl"), ("DMB", "2,4-dimethoxybenzyl"), ("NAP", "naphthalen-2-ylmethyl"), ("Nap", "naphthalen-2-ylmethyl"), ("THP", "tetrahydro-2H-pyran-2-yl"), ("Piv", "pivaloyl"), ("Bz", "benzoyl"), ("Bn", "benzyl"),
    ("Tos", "tosyl"), ("Ts", "tosyl"), ("Ns", "(2-nitrophenyl)sulfonyl"), ("Ms", "methanesulfonyl"), ("Tf", "trifluoromethanesulfonyl"), ("Trt", "trityl"), ("Tr", "trityl"),
    ("TFA", "trifluoroacetyl"), ("Lev", "levulinoyl"), ("Ac", "acetyl"), ("tBu", "tert-butyl"), ("iPr", "isopropyl"), ("nBu", "butyl"), ("Me", "methyl"), ("Et", "ethyl"), ("Ph", "phenyl"),
]
PG_RX = re.compile(r"(?<![A-Za-z])(" + "|".join(re.escape(a) for a, _ in PG) + r")(?![a-z]|[A-Z]{2})")
PG_MAP = dict(PG)

LEAD = re.compile(r"^(?:\s*(?:(?:general )?(?:synthesis|preparation|characteri[sz]ation|formation|isolation|comparison|spectral data|analytical data|data|procedure|spectrum|nmr data)(?: (?:and|&) (?:characteri[sz]ation|spectral data|data))?(?: of| for)?(?: the)?(?: (?:natural|synthetic|title|compound|product))*(?: and synthetic)?\b[:\s]*|"
                  r"(?:compound|product|ester|alcohol|amine|acid|amide|ketone|aldehyde|lactone|intermediate|substrate|ligand|catalyst|example)\s+[\(\[]?(?:S?\d{1,3}[a-z]{0,3}(?:['′]|\*)?)[\)\]]?\s*[:.,\-]?\s+|"
                  r"(?:S?\d{1,2}(?:\.\d{1,3}){1,5}\.?)\s+|(?:the )?(?:known|title|desired|crude|pure|major|minor|new) (?:compound|product|isomer|diastereomer|enantiomer)s?\b[:\s]*|"
                  r"(?:major|minor) (?:diastereo|en?anti)?(?:iso)?mer\b[:,\s]*|\[?[α]\]?D?\b\s*|and\s+|to\s+|of\s+|for\s+|with\s+|giving\s+|afforded\s+|afford\s+|give\s+|gave\s+|yielded\s+|yield\s+|as\s+|from\s+|provided\s+|S\d{1,3}\s+))+", re.I)
OPT_SIGN = re.compile(r"^\s*[\(\[]?\s*(?:\+|-|±|\+/-|-/\+|\(\s*\))\s*[\)\]]\s*-?\s*|^\(\s*(?:\+|-)\s*\)\s*-?\s*|^\(\)\s*-\s*|^(?:d|l|dl|rac)-\(?[+\-±]\)?-|^(?:\(?[+\-]\)?-)")
LABEL = r"(?:[A-Z]{0,3}[-‐]?\d{1,3}[a-zA-Z]{0,3}(?:['′*]|-?[IVX]{1,4})?|[IVX]{1,5}[a-z]?|(?:ent|epi|rac|iso|\([RS+\-±]\)|[RS])-[A-Z]{0,3}\d{1,3}[a-zA-Z]{0,2})"
TRAIL = [
    ("trail_or_alias", re.compile(r"\s*,?\s+(?:or|also (?:known|named|called)(?: as)?|namely|named|a\.?k\.?a\.?|trivially|=)\s+\S.*$", re.I)),
    ("trail_label", re.compile(r"\s*[,;:]?\s*(?:compound|product|intermediate|cpd\.?|comp\.?|alcohol|ester|amine|acid)?\s*[\(\[]\s*(?:compound\s+)?" + LABEL + r"(?:\s*[,/&]\s*" + LABEL + r")*\s*[\)\]]\s*[.:,;]?\s*$")),
    ("trail_label", re.compile(r"\s*[,;:]\s*(?:compound|product|intermediate)?\s*" + LABEL + r"\s*[.:,;]?\s*$")),
    ("trail_label", re.compile(r"\s+(?:compound|product|intermediate)\s+" + LABEL + r"\s*[.:,;]?\s*$", re.I)),
    ("trail_label", re.compile(r"(?<=[a-z\)\]])\s+(?:S?\d{1,3}[a-z]{1,2}|S\d{1,3})\s*[.:,;]?\s*$")),
    ("trail_ref", re.compile(r"\s*[\(\[]?(?:ref\.?|lit\.?|see|CAS|scheme|table|entry|fig(?:ure)?\.?)\b.*$", re.I)),
    ("trail_ref", re.compile(r"\s*\[\s*\d{1,3}(?:\s*[,\-]\s*\d{1,3})*\s*\]\s*$")),
    ("trail_abbrev", re.compile(r"\s*[\(\[]\s*(?!\d)(?!(?:methyl|ethyl|phenyl|acid|ester))[A-Za-z][A-Za-z0-9\-']{1,14}(?:\s[A-Z0-9])?\s*[\)\]]\s*$")),
    ("trail_prose", re.compile(r"\s*[,.;:]?\s+(?:as (?:an?|the|white|yellow)|was |were |is |a (?:white|colou?rless|yellow)|white |colou?rless |yellow |pale |light |brown |orange |red |oil\b|solid\b|(?:was )?(?:obtained|prepared|isolated|synthesi[sz]ed)|yield|according|following|using|from |by |in \d|\d+(?:\.\d+)? ?(?:mg|g|mL|mmol|%)|\(?\d+(?:\.\d+)? ?(?:mg|g|mmol)|mp\b|m\.p|Rf\b|general procedure|dimer of|mixture|major|minor|isomer\b|diastereomer).*$", re.I)),
    ("trail_salt", re.compile(r"\s*,?\s*[\(\[]?\s*(?:mono|di|tri|sesqui|hemi)?\s*(?:hydrate|ethanol solvate|methanol solvate|solvate|(?:potassium|sodium|lithium|ammonium|TFA|trifluoroacetate|trifluoroacetic acid|formate|HCl|hydrochloride|HBr|hydrobromide|triethylammonium) salt|(?:x|·|•|\*|\.)\s*\d?\s*(?:HCl|TFA|H2O|HBr))\s*[\)\]]?\s*$", re.I)),
]
ACIDWORDS = {"acid", "ester", "anhydride", "hydrochloride", "dihydrochloride", "hydrobromide", "chloride", "bromide", "iodide", "fluoride", "azide", "oxide", "dioxide", "hydroxide", "cyanide", "ether", "ketone", "sulfone", "sulfoxide",
             "sulfide", "disulfide", "amide", "tetrafluoroborate", "hexafluorophosphate", "triflate", "trifluoroacetate", "formate", "acetate", "salt", "hydrate", "alcohol", "lactone", "imide", "oxime", "hydrazone", "phosphate", "nitrate", "and", "borane"}


def ascii_(n):
    n = n.translate(PRIME); n = DASH.sub("-", n)
    for a, b in {"″": "''", "‴": "'''", '"': "''", "”": "''", "“": "''", "→": "→", "ß": "β", "Ⅱ": "II", "，": ",", "（": "(", "）": ")", "［": "[", "］": "]", "ﬂ": "fl", "ﬁ": "fi", "ﬀ": "ff", "ﬃ": "ffi",
                 "\u200b": "", "\ufeff": "", "Î±": "α", "Î²": "β", "\uf061": "α", "\uf062": "β", "ɑ": "α", "𝛼": "α", "𝛽": "β", "⟶": "→", "--->": "→", "-->": "→", "->": "→", "˗": "-", "ˈ": "'", "Δ": "Δ"}.items():
        n = n.replace(a, b)
    n = re.sub(r"-{2,}", "-", n)
    return re.sub(r"\s+", " ", n).strip()


def spacing(n):
    """Undo PDF spacing and line-wrap damage that cannot change the chemistry."""
    n = re.sub(r"\s*([,])\s*(?=\d|[NOSPCRHαβ]['\d,\-)\]]|[a-g]\b|[RSEZ]\b)", r"\1", n)        # "1, 3a, 4"
    n = re.sub(r"(?<=\d)\s+(?=[a-f]?[RSH]\b|[a-f][,)\-RSH'])", "", n)                                    # "3 aR"
    n = re.sub(r"(?<=[\[(])\s+|\s+(?=[\])])", "", n)
    n = re.sub(r"\s*-\s+|\s+-\s*", "-", n)
    n = re.sub(r"(?<=[\])])\s+(?=[\[(]|-|[a-z]{3,}(?:yl|o|oxy|idene|ane|ene|ine|one|ol|ate|amide|amine|al|oate|ole|ide)\b)(?!acid|ester)", "", n)
    n = re.sub(r"(?<=\d)\s+(?=['])|(?<=['])\s+(?=[,\-RSH])", "", n)
    n = re.sub(r"(?<=\d),\s*(?=-)", "", n)
    return n


def locants(n):
    n = re.sub(r"(?<![A-Za-z\d])(\d{1,2})-([a-g])(?='*(?:[RSH](?![a-z])|yl\b|[,)\-]))", r"\1\2", n)            # "3-aH", "4-a'S": stray hyphen before a fusion letter
    n = re.sub(r"(?<=[,(\[\-])(\d{1,2}[a-g]?'*)\s?-\s?([RS])(?=[,)])", r"\1\2", n)                            # "(2-R,3-S)"
    n = re.sub(r"(?<![\w)])(\d{1,2}[a-g]?'*)\s?\(\s?([RSEZ])\s?\)(?=-|,)", r"(\1\2)", n)                       # "5(S)-" -> "(5S)-"
    n = re.sub(r"\)\s?,\s?\((?=\d{1,2}[a-g]?'*[RSEZ]\))", ",", n)
    n = re.sub(r"\((\d{1,2}[a-g]?)([RS])\s?;\s?", r"(\1\2,", n)
    n = re.sub(r"(?<=[\dRSEZ]);\s?(?=\d)", ",", n)
    n = re.sub(r"(?<=\d)\.(?=\d+[,\-'a-g])", ",", n)                                                           # "1.2-di"
    n = re.sub(r"^\(\s*([RSEZ](?:\s*,\s*[RSEZ])*)\s*\)\s*-?\s*(?=[A-Za-z\d(\[])", lambda m: "(" + re.sub(r"\s", "", m.group(1)) + ")-", n)
    n = re.sub(r"(?<=[a-z])(?=\((?:\d{1,2}[a-g]?'*[RSEZ],?)+\)-)", "-", n)
    n = re.sub(r"\[(\d{1,2}[a-g]?'*[RS](?:,\d{1,2}[a-g]?'*[RSEZ])*)\]-", r"(\1)-", n)
    n = re.sub(r"(?<=[RSEZ])\)(?=[A-Za-z\d\[(])", ")-", n)
    n = re.sub(r"(?<=\d)(?=(?:di|tri|tetra|penta|hexa|bis)?(?:methyl|ethyl|propyl|butyl|phenyl|benzyl|hydroxy|methoxy|ethoxy|chloro|bromo|fluoro|iodo|nitro|amino|oxo|cyano|acetyl|hydro|allyl|vinyl|tosyl|isopropyl)\w*)(?<![\^])", "-", n) if re.search(r"\d(?:di|tri|tetra)?(?:methyl|ethyl|phenyl|benzyl|hydroxy|methoxy|chloro|bromo|fluoro|nitro|oxo|amino|hydro)", n) else n
    n = re.sub(r"(?<=[a-z\)\]])(?=\d{1,2}(?:,\d{1,2})*-(?:di|tri|tetra|bis)?(?:methyl|ethyl|phenyl|benzyl|hydroxy|methoxy|chloro|bromo|fluoro|nitro|oxo|amino|yl|one|ol|hydro|carb))", "-", n)
    n = re.sub(r"(?<=\d)-\s?,", ",", n)
    n = re.sub(r",{2,}", ",", n)
    return n


def dl(n):
    """Small-capital D/L printed or extracted in lower case; OPSIN 2.10 otherwise reads 'α-d-' as deuterium."""
    n = re.sub(r"(?<![A-Za-z])([αβ])\s?-?\s?([DLdl])\s?-?\s?(?=" + SUGARS + ")", lambda m: f"{m.group(1)}-{m.group(2).upper()}-", n, flags=re.I)
    n = re.sub(r"(?<![A-Za-z])([dl])\s?-\s?(?=" + SUGARS + ")", lambda m: m.group(1).upper() + "-", n, flags=re.I)
    n = re.sub(r"(?<![A-Za-z\d])(alpha|beta)\s?-?\s?([DLdl])\s?-\s?(?=" + SUGARS + ")", lambda m: f"{m.group(1).lower()}-{m.group(2).upper()}-", n, flags=re.I)
    n = re.sub(r"\(\s*1\s*(?:-|,|/)\s*([2-6])'?\s*\)-?(?=[αβA-Z\d(\[])", r"(1→\1)-", n) if re.search(r"pyranos|furanos", n) else n
    n = re.sub(r"\s*→\s*", "→", n)
    n = re.sub(r"(?<=yl)\s?\((\d)→(\d)\)-?\s?", r"-(\1→\2)-", n)
    return n


HET = re.compile(r"(?<=[-\d,'(\[])([ONSP])(?=(?:benz|acet|iso|tri(?!deut)|tert|methyl|methox|ethyl|ethox|phen|di[a-z]|levul|allyl|tos|piv|sil|trityl|naph|butyl|butox|propyl|carb|sulf|mes|chlor|bis|hydroxy|pyran|gluc|galact)[a-z]*)")


def dropped_hyphen(n):
    """Hyphen lost at a PDF line end: 'tri-Obenzyl', 'N,Ndimethyl', 'P,Pdiphenyl', 'ptolyl'."""
    n = HET.sub(r"\1-", n)
    n = re.sub(r"(?<![A-Za-z])([opm])(?=(?:tolyl|anisyl|cresol|cymene|xylyl|bromo|chloro|fluoro|nitro|methoxy|toluoyl)[a-z]*)", r"\1-", n)
    n = re.sub(r"(?<![A-Za-z\d])a-(?=[DL]-[a-z])", "α-", n); n = re.sub(r"(?<![A-Za-z\d])b-(?=[DL]-[a-z])", "β-", n)
    n = re.sub(r"(?<![A-Za-z])(\d{1,2})-([a-g]\d)(?=[RSH,)\-'])", r"\1\2", n)                                     # "3-a1R" -> "3a1R"
    n = re.sub(r"(?i)-protected\s+", "-", n)
    n = re.sub(r"(?<=yl)(?=[αβ]-[DL]-)", "-", n); n = re.sub(r"(?<=ylidene)(?=[DL]-)", "-", n)
    n = re.sub(r"(?<=\d)(?=[αβ],\d)|(?<=\d)\s(?=[αβ]\b)", "", n)
    return n


def words(n):
    n = re.sub(r"\b(?:[tT]|tert|Tert|TERT|ter|terc)[.\s]?-?\s?(?=[bB]ut(?:yl|oxy|an|ane)\w*)", lambda m: "tert-", n)
    n = re.sub(r"\btert-B", "tert-b", n)
    n = re.sub(r"(?<![A-Za-z])(?:i|iso)-?(?=[Pp]rop(?:yl|oxy|an))", "iso", n); n = n.replace("isoP", "isop")
    n = re.sub(r"(?<![A-Za-z])n-?(?=(?:but|pent|hex|hept|oct|prop|non|dec|dodec)(?:yl|oxy|ano))", "", n, flags=re.I)
    n = re.sub(r"\bs(?:ec)?-?(?=[Bb]ut(?:yl|oxy))", "sec-", n)
    for a, b in [(r"flouro", "fluoro"), (r"fluro", "fluoro"), (r"flourо", "fluoro"), (r"cloro(?!f)", "chloro"), (r"pheyl", "phenyl"), (r"phenly", "phenyl"), (r"methly", "methyl"), (r"mehtyl", "methyl"), (r"metyl", "methyl"), (r"ethly", "ethyl"), (r"benzly", "benzyl"),
                 (r"pyrolidin", "pyrrolidin"), (r"pyrollidin", "pyrrolidin"), (r"pyrrolidn", "pyrrolidin"), (r"piperdin", "piperidin"), (r"(?<!pro)pyrazo\b", "pyrazol"), (r"napthal", "naphthal"), (r"naphtal", "naphthal"), (r"napht?yl", "naphthyl"), (r"diazapane", "diazepane"), (r"carboxlate", "carboxylate"),
                 (r"carboxylat\b", "carboxylate"), (r"carbamat\b", "carbamate"), (r"benzoat\b", "benzoate"), (r"acetat\b", "acetate"), (r"thiophen(?=-\d)", "thiophen"), (r"sulph", "sulf"), (r"aluminium", "aluminum"), (r"glucopyranozyl", "glucopyranosyl"), (r"pyranozyl", "pyranosyl"), (r"pyranosid\b", "pyranoside"),
                 (r"trifluoromethy(?!l)", "trifluoromethyl"), (r"dimethy(?!l)", "dimethyl"), (r"pheny(?!l)", "phenyl"), (r"methoxyl(?=[a-z\-])", "methoxy"), (r"hydroxyl(?=[a-z\-])", "hydroxy"), (r"acetoxyl(?=[\-a-z])", "acetoxy"), (r"hexaydro|hexahyrdo|hexahydo(?!r)", "hexahydro"), (r"octahyrdo|octahydo(?!r)", "octahydro"), (r"copyranosid", "copyranosid"), (r"oicacid", "oic acid"), (r"ylicacid", "ylic acid"), (r"\bbenzo\[d\]\[1\.2\.3\]", "benzo[d][1,2,3]"), (r"cylco", "cyclo"), (r"cycol", "cyclo"), (r"imidazo?ldin", "imidazolidin"), (r"oxazoldin", "oxazolidin"),
                 (r"tetrahyrdo|tetrahydo(?!r)|tetrathydro|tetrahyro", "tetrahydro"), (r"dihyrdo|dihydo(?!r)|dihyro(?!x)", "dihydro"), (r"isobenzofuran", "isobenzofuran"), (r"carbald?eh?yde", "carbaldehyde"), (r"carbonitril\b", "carbonitrile"), (r"iso?quinolon(?=e)", "isoquinolon"), (r"amin\b", "amine"), (r"\bN,N\b(?=di)", "N,N-")]:
        n = re.sub(a, b, n)
    return n


def expand_pg(n):
    def rep(m):
        return "(" + PG_MAP[m.group(1)] + ")"
    x = re.sub(r"(?<![A-Za-z])O(Me|Et|Bn|Ph|Bz|Ac|TBS|TBDMS|TBDPS|TIPS|TES|TMS|MOM|PMB|Ts|Tf|Ms|Piv)(?![a-z])", lambda m: {"Me": "methoxy", "Et": "ethoxy", "Bn": "benzyloxy", "Ph": "phenoxy", "Bz": "benzoyloxy", "Ac": "acetoxy"}.get(m.group(1), "((" + PG_MAP[m.group(1)] + ")oxy)"), n)
    y = PG_RX.sub(rep, x)
    y = re.sub(r"\)(?=[a-z])", ")", y)
    return y


def balance(n):
    """Close or drop unbalanced brackets at the ends. Risky: needs mass evidence."""
    out = []
    o, c = n.count("("), n.count(")"); so, sc = n.count("["), n.count("]")
    if o == c + 1 and so == sc:
        out.append(n + ")")
        if n.startswith("("): out.append(n[1:])
        out += [n[:m.start()] + ")" + n[m.start():] for m in re.finditer(r"(?<=yl)(?=-?[a-z\[(])|(?<=oxy)(?=[a-z])|(?<=yl)(?=\s)", n)][:12]
        out += [n[:m.start()] + n[m.end():] for m in re.finditer(r"\(", n)][:8]
    if c == o + 1 and so == sc:
        if n.endswith(")"): out.append(n[:-1])
        out.append("(" + n)
        out += [n[:m.start()] + n[m.end():] for m in re.finditer(r"\)", n)][:8]
    if so == sc + 1 and o == c: out += [n + "]"] + [n[:m.start()] + n[m.end():] for m in re.finditer(r"\[", n)][:6]
    if sc == so + 1 and o == c: out += ["[" + n] + [n[:m.start()] + n[m.end():] for m in re.finditer(r"\]", n)][:6]
    if o == c + 1 and sc == so + 1:
        i = n.rfind("]"); out.append(n[:i] + ")" + n[i + 1:])
    if c == o + 1 and so == sc + 1:
        i = n.rfind(")"); out.append(n[:i] + "]" + n[i + 1:])
    return out


def unspace(n, limit=6):
    """All ways of joining words that a PDF line wrap may have split. Risky."""
    toks = n.split(" ")
    if not 2 <= len(toks) <= limit + 1: return []
    out = []
    for mask in range(1, 2 ** (len(toks) - 1)):
        s = toks[0]
        for i, t in enumerate(toks[1:]):
            s += ("" if mask >> i & 1 else " ") + t
        out.append(s)
    return out


def ester_hyphen(n):
    """'Dimethyl-1-(...)-dicarboxylate' and 'Methyl-(S)-2-...oate': hyphen printed where the ester alkyl needs a space."""
    m = re.match(r"^((?:\([^()]*\)-)?(?:di|tri|bis)?-?(?:tert-|iso|sec-)?(?:methyl|ethyl|propyl|butyl|allyl|benzyl|phenyl|isopropyl|cyclohexyl|menthyl|pentyl|hexyl|octyl|trichloroethyl|2,2,2-trichloroethyl|4-methoxyphenyl|4-nitrophenyl|4-methoxybenzyl|p-tolyl))-(?=[\d(\[NOSαβDL])(.*(?:ate|ide|oside|onate|ite)s?(?:\s.*)?)$", n, re.I)
    return [m.group(1) + " " + m.group(2)] if m else []


def has_relative(n):
    return bool(re.search(r"\(\s*±\s*\)|\brac(?:emic)?\b|\brel-|[RS]\*|\(\s*\+/-\s*\)|\bdl-|\bDL-|\d[RS]S?/\d?[RS]|[RS]/[RS]|α/β|diastereomer|mixture|epimer|\band\b.*\([RS\d]", n, re.I if False else 0))


def base(name):
    """Cosmetic normal form plus the tags of the rules that changed something."""
    tags = []
    def step(tag, f, x):
        y = f(x)
        if y != x and tag not in tags: tags.append(tag)
        return y
    n = step("unicode", ascii_, name)
    for _ in range(3):
        m = n
        n = step("lead_junk", lambda x: LEAD.sub("", x).strip(), n)
        n = step("optical_sign", lambda x: OPT_SIGN.sub("", x).strip(), n)
        for tag, rx in TRAIL:
            n2 = rx.sub("", n).strip(" .,;:")
            if len(n2) >= 5 and n2 != n.strip(" .,;:"): n = n2; tags.append(tag) if tag not in tags else None
        n = n.strip(" .,;:-")
        if n.startswith("(") and n.endswith(")"):
            depth = 0
            for i, ch in enumerate(n):
                depth += ch == "("; depth -= ch == ")"
                if depth == 0: break
            if i == len(n) - 1 and len(n) > 8: n = n[1:-1]; tags.append("outer_brackets") if "outer_brackets" not in tags else None
        if n == m: break
    n = step("spacing", spacing, n)
    n = step("locant_format", locants, n)
    n = step("dl_case", dl, n)
    n = step("dropped_hyphen", dropped_hyphen, n)
    n = step("word_typo", words, n)
    return n, tags


def unlocanted_stereo(name):
    """'(S,S)-name' -> ('name', 'S', 2). OPSIN rejects these; if the flat structure has exactly that many stereocentres the
    assignment is unique and `apply_uniform` can enumerate it."""
    m = re.match(r"^\(?(?:[+\-]\)?-)?\((R|S)((?:,\s?\1)+)\)-?(.+)$", name)
    return (m.group(3), m.group(1), 1 + m.group(2).count(m.group(1))) if m and not re.search(r"\(\d*[a-g]?'*[RS]", m.group(3)) else None


def apply_uniform(flat_smiles, descriptor, n):
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler  # noqa: F401  (registers Chem.rdCIPLabeler)
    from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions
    m = Chem.MolFromSmiles(flat_smiles)
    if m is None: return None
    c = Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False)
    if len(c) != n or any(x[1] != "?" for x in c): return None
    hits = set()
    for x in EnumerateStereoisomers(m, options=StereoEnumerationOptions(onlyUnassigned=True, maxIsomers=64)):
        x = Chem.MolFromSmiles(Chem.MolToSmiles(x)); Chem.rdCIPLabeler.AssignCIPLabels(x)
        lab = [a.GetProp("_CIPCode") for a in x.GetAtoms() if a.HasProp("_CIPCode")]
        if len(lab) == n and set(lab) == {descriptor}: hits.add(Chem.MolToSmiles(x))
    return hits.pop() if len(hits) == 1 else None


def isotope_ok(name, smiles):
    """OPSIN 2.10 can turn a small-capital D of a sugar into deuterium; accept isotopes only when the name announces them."""
    return not re.search(r"\[\d+[A-Z]", smiles) or bool(re.search(r"deuter|triti|-d\d|\bd\d|\d*H\d*[\])]|\[\s?\d*(?:2H|D|13C|15N|18O|14C|3H)|-?13C|15N|18F|[\[(]\d*-?D\d?[\])]", name))


def variants(name):
    out, seen = [], set()
    def add(x, tags, risky):
        x = x.strip()
        if x and x not in seen: seen.add(x); out.append((x, tuple(tags), risky))
    n, t = base(name)
    a = ascii_(name)
    add(a, ["unicode"] if a != name else ["as_is"], False)
    add(dl(a), ["dl_case"], False)
    add(n, t or ["as_is"], False)
    # each trailing/leading cut can remove real name parts, so also keep the uncut spelling repairs
    m = words(dropped_hyphen(dl(locants(spacing(a))))); add(m, ["spacing/locants"], False)
    e = expand_pg(n)
    if e != n: add(e, t + ["protecting_group"], False)
    e2 = expand_pg(m)
    if e2 != m: add(e2, ["protecting_group"], False)
    for b, tt in ((n, t), (e, t + (["protecting_group"] if e != n else []))):
        for x in ester_hyphen(b): add(x, tt + ["ester_hyphen"], False)
        x = re.sub(r"^((?:tert-|iso|sec-)?(?:methyl|ethyl|butyl|benzyl|allyl|propyl|phenyl))(?=\((?:\d|[RSEZ]))", r"\1 ", b, flags=re.I)
        if x != b: add(x, tt + ["ester_space"], False)
        x = re.sub(r"(?<=yl)-(?=(?:α|β|alpha|beta)-[DL]-\w+(?:pyranoside|furanoside)$)", " ", b)
        if x != b: add(x, tt + ["ester_space"], False)
        for y in balance(b): add(y, tt + ["bracket_repair"], True)
        for y in unspace(b): add(y, tt + ["word_join"], True)
        if "," in b:
            y = re.sub(r"(?<=[a-z\)]),\s?(?=[a-z\d(])", "-", b)
            if y != b: add(y, tt + ["comma_for_hyphen"], True)
    return out


if __name__ == "__main__":
    import sys
    for l in sys.stdin:
        for v in variants(l.rstrip("\n")): print(v)
