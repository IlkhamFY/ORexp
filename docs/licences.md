# Licences

Licences come from the open-access metadata of each article. Only explicit Creative Commons licence strings are accepted.

| File | Source licences | Records |
|---|---|---:|
| `orexp_commercial.parquet` | CC BY, CC0, CC BY-ND | 58,015 |
| `orexp_non_commercial.parquet` | CC BY-NC, CC BY-NC-ND, CC BY-NC-SA | 23,527 |

- 8,328 extracted records whose article has no established licence, or only a text-and-data-mining statement, are not
  redistributed. They are listed in `orexp_withheld_records.parquet` by record id, PMCID, DOI, article part, article
  version and the character position of the [α] statement, and `scripts/rebuild_withheld.py` reads them from the PMC
  Open Access files. They supply the values of 2,504 of the 23,580 benchmark units, which are released without values.
- Values, conditions, names and structures are released for every record in both files. The source excerpt is
  released verbatim only for CC BY and CC0 articles; for the others the excerpt is replaced by character offsets
  into the normalized article text.
- Records from CC BY-ND articles (2) and CC BY-NC-ND articles (8,634) are marked `nd_source_licence`.
- Attribute each record through its DOI or PMCID. Article full text, PDFs and figures are not redistributed.

Code in this repository is MIT-licensed.
