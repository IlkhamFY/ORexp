"""Rebuild the ORexp records and benchmark values that are not redistributed.

Records from articles without an explicit Creative Commons licence are released as identifiers only
(data/orexp_withheld_records.parquet): source article, part (main text or supporting information) and the
character position of the [α] statement in the normalized article text. This script normalizes your own copy of
each article, reads the value and conditions at that position, and fills the withheld units of the benchmark set.

  python scripts/rebuild_withheld.py RELEASE_DIR OUT_DIR [--si-dir DIR] [--text-dir DIR]

Article files come from the public PMC Open Access bucket (https://pmc-oa-opendata.s3.amazonaws.com/), using the
article version recorded in `pmc_version`. Main-text records use the plain-text file. Supporting-information records
use every SI file of the article (PDF or DOCX, the article PDF itself excluded, files over 60 MB skipped) in bucket
listing order, PDF converted with `pdftotext -raw` (poppler) and DOCX reduced to its paragraph text, concatenated
with a newline after each file. Put your own copies in --text-dir or --si-dir as PMCxxxx.txt to skip the download.

Outputs: OUT_DIR/orexp_withheld_rebuilt.parquet (one row per withheld record, with parse status) and
OUT_DIR/benchmark_units_rebuilt.parquet (the full benchmark set with withheld units filled where every record of
the unit was recovered).
"""
import argparse, io, re, subprocess, sys, tempfile, urllib.request, zipfile
from pathlib import Path
import numpy as np, pandas as pd

DASHES = "\u2010\u2011\u2012\u2013\u2014\u2015\u2212"
SPACES = "\u00a0\u2007\u202f\u2009\u200a\u2008\u2002\u2003"
PUA = {0xF06E: "ν", 0xF064: "δ", 0xF06D: "μ", 0xF06C: "λ", 0xF061: "α", 0xF062: "β", 0xF067: "γ", 0xF02D: "-",
       0xF0B0: "°", 0xF0B1: "±", 0xF0B4: "×", 0xF0BB: "≈", 0xF0A3: "≤", 0xF0B3: "≥", 0xF07E: "~", 0xF0AE: "→",
       0xF0E6: "(", 0xF0F6: ")", 0xF0A2: "′", 0xF0B2: "″"}
WAVELENGTHS = {589, 578, 546, 436, 405, 365}


def normalize(text):
    """Normalization used for the stored character positions."""
    if not text: return ""
    text = re.sub(r"\b(1|13|19|31)[ \t]*\n?[ \t]*([HCFP])(?=\s*(?:\{[^}]{0,8}\}\s*)?[-\s]?NMR)", r"\1\2", text)
    text = re.sub("[\uf000-\uf0ff]", lambda m: PUA.get(ord(m.group(0)), " "), text)
    text = re.sub(r"(?<=\w)-\s*\n\s*(?=\w)", "", text)
    text = text.replace("\r", " ").replace("\n", " ")
    for d in DASHES: text = text.replace(d, "-")
    for s in SPACES: text = text.replace(s, " ")
    return re.sub(r"[ \t]{2,}", " ", text)


NUM = r"[+\-±]?\s?\d+(?:\.\d+)?"


def parse_at(text, pos):
    """Read value, temperature, wavelength and concentration from the [α] statement starting at pos."""
    seg = text[pos:pos + 90]
    m = re.match(r"\s*\[\s*[αa]\s*\]", seg)
    if not m: return None
    rest = seg[m.end():]
    head = re.split(r"[(;]", rest, maxsplit=1)[0]
    if "=" in head:
        hdr, val = head.split("=", 1)
        v = re.match(r"\s*(" + NUM + r")", val)
        nums_hdr = re.findall(r"\d+(?:\.\d+)?", hdr)
    else:
        found = list(re.finditer("(" + NUM + ")", head))
        if not found: return None
        v = found[-1]
        nums_hdr = [re.sub(r"[^\d.]", "", f.group(0)) for f in found[:-1]]
    if not v: return None
    value = float(re.sub(r"\s", "", v.group(1)).replace("±", ""))
    T = wl = None
    for n in nums_hdr:
        x = float(n)
        if x in WAVELENGTHS and wl is None: wl = x
        elif T is None: T = x
    if wl is None: wl = 589.0 if re.search(r"D", head) else None
    c = re.search(r"\(\s*c\s*[=:]?\s*(\d+(?:\.\d+)?)\s*(?:g/100\s*mL|mg/mL|g/dL)?\s*,\s*([^)]{1,40})\)", rest[:80])
    return {"value_deg": value, "temperature_C": T, "wavelength_nm": wl,
            "concentration": float(c.group(1)) if c else None, "solvent_raw": c.group(2).strip() if c else None}


def fetch_main(pmcid, text_dir, version=None):
    if text_dir and (Path(text_dir) / f"{pmcid}.txt").exists():
        return (Path(text_dir) / f"{pmcid}.txt").read_text(errors="replace")
    versions = ([int(version)] if version and version == version else []) + [v for v in range(1, 6) if v != version]
    for ver in versions:
        url = f"https://pmc-oa-opendata.s3.amazonaws.com/{pmcid}.{ver}/{pmcid}.{ver}.txt"
        try:
            with urllib.request.urlopen(url, timeout=60) as r: return r.read().decode("utf-8", "replace")
        except Exception:
            continue
    return None


S3 = "https://pmc-oa-opendata.s3.amazonaws.com"


def _get(url, timeout=180):
    with urllib.request.urlopen(url, timeout=timeout) as r: return r.read()


def fetch_si(pmcid, si_dir, version=None):
    if si_dir and (Path(si_dir) / f"{pmcid}.txt").exists():
        return (Path(si_dir) / f"{pmcid}.txt").read_text(errors="replace")
    try:
        x = _get(f"{S3}/?list-type=2&prefix={pmcid}.").decode()
    except Exception:
        return None
    keys = re.findall(r"<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>", x)
    if not keys: return None
    vs = sorted({int(k.split("/")[0].split(".")[1]) for k, _ in keys})
    v = int(version) if version and version == version and int(version) in vs else vs[-1]
    txt = ""
    for k, s in keys:
        if not k.startswith(f"{pmcid}.{v}/") or not re.search(r"\.(pdf|docx)$", k, re.I) or k.endswith(f"{pmcid}.{v}.pdf") or int(s) > 60e6:
            continue
        b = _get(f"{S3}/{k}")
        if k.lower().endswith(".docx"):
            try:
                doc = zipfile.ZipFile(io.BytesIO(b)).read("word/document.xml").decode("utf-8", "replace")
                txt += re.sub(r"<[^>]+>", "", re.sub(r"</w:p>", "\n", doc)) + "\n"
            except Exception:
                pass
        else:
            with tempfile.NamedTemporaryFile(suffix=".pdf") as f:
                f.write(b); f.flush()
                txt += subprocess.run(["pdftotext", "-raw", f.name, "-"], capture_output=True, text=True, timeout=300).stdout + "\n"
    return txt or None


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("release"); ap.add_argument("out")
    ap.add_argument("--si-dir"); ap.add_argument("--text-dir"); a = ap.parse_args()
    rel, out = Path(a.release) / "data", Path(a.out); out.mkdir(parents=True, exist_ok=True)
    w = pd.read_parquet(rel / "orexp_withheld_records.parquet")
    rows = []
    for (pmcid, part), g in w.groupby(["pmcid", "source_part"]):
        ver = g.pmc_version.dropna().iloc[0] if g.pmc_version.notna().any() else None
        raw = fetch_main(pmcid, a.text_dir, ver) if part == "main" else fetch_si(pmcid, a.si_dir, ver)
        text = normalize(raw) if raw else None
        for r in g.itertuples():
            p = parse_at(text, r.mark_char) if text else None
            rows.append({"record_id": r.record_id, "status": "ok" if p else ("no_text" if text is None else "no_statement"), **(p or {})})
        print(pmcid, part, len(g), "ok" if text else "no text", file=sys.stderr)
    rb = w.merge(pd.DataFrame(rows), on="record_id", how="left")
    rb.to_parquet(out / "orexp_withheld_rebuilt.parquet", index=False)
    fill_units(rel, rb, out)


def fill_units(rel, rb, out):
    """Benchmark units: unit value = median over its records, as in the modelling set."""
    units = pd.read_parquet(rel / "orexp_benchmark_units.parquet")
    um = pd.read_parquet(rel / "orexp_benchmark_unit_records.parquet")
    got = um.loc[um.withheld, ["record_id", "inchikey", "solvent"]].merge(
        rb[["record_id", "status", "value_deg", "temperature_C", "concentration"]], on="record_id", how="left")
    ok = got.groupby(["inchikey", "solvent"]).status.agg(lambda s: (s == "ok").all())
    med = got.groupby(["inchikey", "solvent"])[["value_deg", "temperature_C", "concentration"]].median()
    for i, k in enumerate(zip(units.inchikey, units.solvent)):
        if units.at[i, "withheld"] and k in ok.index and ok[k]:
            v = float(med.loc[k, "value_deg"])
            units.loc[i, ["value", "T", "conc"]] = [v, med.loc[k, "temperature_C"], med.loc[k, "concentration"]]
            units.loc[i, "sign"] = float(v > 0); units.loc[i, "logabs"] = float(np.log10(1 + abs(v)))
    units.to_parquet(out / "benchmark_units_rebuilt.parquet", index=False)
    print(rb.status.value_counts().to_dict(), "units filled:", int(units.withheld.sum() - units.value.isna().sum()), "of", int(units.withheld.sum()))


if __name__ == "__main__":
    main()
