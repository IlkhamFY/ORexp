"""Resolve the bibliography, retaining only metadata and content checks, not full text."""

import hashlib
import re
import pandas as pd
import requests
import pymupdf
from inputs import CACHE, OUT

DOIS = [
    "10.1039/d6dd00766j",
    "10.1021/acs.jcim.0c00876",
    "10.1016/j.saa.2019.117289",
    "10.1021/acs.jcim.4c02374",
    "10.5281/zenodo.13380412",
    "10.1002/chir.70156",
    "10.1038/s43588-024-00757-7",
    "10.1038/s41597-025-05929-2",
    "10.6084/m9.figshare.27763119",
    "10.1186/s13321-024-00849-6",
    "10.1021/acs.jcim.4c02259",
    "10.1007/978-3-031-43418-1_3",
    "10.48550/arXiv.2506.15792",
    "10.48550/arXiv.2012.00094",
    "10.48550/arXiv.2110.04383",
    "10.1063/5.0020543",
    "10.1021/acs.jpca.1c00803",
    "10.1002/chir.20789",
    "10.48550/arXiv.2506.23971",
]
SHI = "https://proceedings.iclr.cc/paper_files/paper/2026/file/13b2f88be223cd2b4d6be67b56e02fa8-Paper-Conference.pdf"
ZHU = "https://pubs.rsc.org/en/content/articlehtml/2027/dd/d6dd00766j"


def resolve(doi):
    url = "https://api.crossref.org/works/" + doi
    try:
        if doi.startswith(("10.48550", "10.5281", "10.6084")):
            url = "https://doi.org/" + doi
            r = requests.get(url, allow_redirects=False, timeout=15)
            return dict(
                id=doi,
                source=url,
                status=r.status_code,
                location=r.headers.get("Location"),
            )
        r = requests.get(url, timeout=15)
        if not r.ok:
            return dict(id=doi, source=url, status=r.status_code)
        meta = r.json()["message"]
        assert meta["DOI"].casefold() == doi.casefold()
        return dict(
            id=doi,
            source=url,
            status=r.status_code,
            title=meta["title"][0],
            authors="; ".join(
                a.get("family", a.get("name", "")) for a in meta.get("author", [])
            ),
            issued=meta["issued"]["date-parts"][0],
            online=meta.get("published-online", {}).get("date-parts", [None])[0],
            journal=meta["container-title"][0],
            location=meta["URL"],
        )
    except (requests.RequestException, KeyError, IndexError, ValueError) as e:
        return dict(id=doi, source=url, status=type(e).__name__)


def source_checks(url, name, terms):
    try:
        r = requests.get(url, timeout=25)
        r.raise_for_status()
        if name == "Shi":
            with pymupdf.open(stream=r.content, filetype="pdf") as src:
                text = "\n".join(page.get_text() for page in src)
        else:
            text = re.sub(r"<[^>]+>", " ", r.content.decode("utf8", errors="replace"))
        (CACHE / (name + ".txt")).write_text(text)
        joined = re.sub(r"\s+", "", text).casefold()
        return dict(
            id=name,
            source=url,
            status=r.status_code,
            location=r.url,
            digest=hashlib.sha256(r.content).hexdigest(),
            terms="; ".join(t for t in terms if t.casefold() in joined),
        )
    except requests.RequestException as e:
        return dict(id=name, source=url, status=str(e))


if __name__ == "__main__":
    rows = [resolve(doi) for doi in DOIS]
    rows.append(
        source_checks(
            SHI,
            "Shi",
            [
                "ChiDeK",
                "ChiralDeterminantKernels",
                "Shi",
                "69.2",
                "650",
                "1,192",
                "CAM-B3LYP",
                "589.3",
                "ACMP",
            ],
        )
    )
    rows.append(
        source_checks(
            ZHU,
            "Zhu",
            [
                "King-Smith",
                "Zhu",
                "154,283",
                "154283",
                "5-fold",
                "0.746",
                "MAPC",
                "GraphSAGE",
            ],
        )
    )
    pd.DataFrame(rows).to_csv(OUT / "references.csv", index=False)
