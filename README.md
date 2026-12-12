<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/orexp_logo_dark.svg">
    <img src="figures/orexp_logo.svg" alt="ORexp" width="520">
  </picture>
</p>

<p align="center">
  <a href="https://chemai-lab.com/orexp/"><img src="https://img.shields.io/badge/explorer-chemai--lab.com%2Forexp-EA580C" alt="Explorer"></a>
  <a href="https://huggingface.co/datasets/ilkhamfy/ORexp"><img src="https://img.shields.io/badge/%F0%9F%A4%97%20Hugging%20Face-ORexp-C2410C" alt="Hugging Face"></a>
  <img src="https://img.shields.io/badge/data-CC--BY--4.0%20%2B%20source%20licences-6B7280" alt="Data licence">
</p>

Measured optical rotations are reported in the experimental sections of thousands of papers, but few of them
are available in machine-readable form. ORexp extracts specific rotations, [α], from open-access articles and their
supporting information, keeps the measurement conditions as written, and links each value to a structure where
the compound name can be resolved.

## Data

| | Records |
|---|---:|
| Specific rotations released | 81,542 |
| Experimental (not quoted from earlier work) | 79,114 |
| Tier A: checked structure, every stereocentre assigned | 22,578 |
| Articles | 8,134 |
| Distinct structures | 27,031 |

Two files, split by source licence: `orexp_commercial.parquet` (58,015 records from CC BY, CC0 and CC BY-ND articles)
and `orexp_non_commercial.parquet` (23,527 records from CC BY-NC, CC BY-NC-ND and CC BY-NC-SA articles). Records from
articles without an explicit Creative Commons licence are not released. Fields: [`docs/fields.md`](docs/fields.md);
licences: [`docs/licences.md`](docs/licences.md).

Computed conformers (ETKDGv3 + MMFF94) for the released structures are in `geometry/` on Hugging Face; [`scripts/geometry/build_mmff.py`](scripts/geometry/build_mmff.py) regenerates them. Record-level corrections of v0.2 are in [`scripts/release_fixes.py`](scripts/release_fixes.py).

## Get the data

```python
import pandas as pd
from huggingface_hub import hf_hub_download

path = hf_hub_download("ilkhamfy/ORexp", "data/orexp_commercial.parquet", repo_type="dataset")
df = pd.read_parquet(path)
tier_a = df[(df.tier == "A") & ~df.literature_value]
```

## Benchmark

`data/orexp_benchmark_units.parquet` on Hugging Face holds the 23,580 benchmark units (one structure in one solvent,
tier A, 589 nm) with the random, scaffold, enantiomer, article and time split columns. 2,504 units come only from
articles without an explicit Creative Commons licence; they are listed without values and
[`scripts/rebuild_withheld.py`](scripts/rebuild_withheld.py) restores them from the PMC Open Access files.

```bash
hf download ilkhamfy/ORexp --repo-type dataset --local-dir orexp
python scripts/rebuild_withheld.py orexp rebuilt            # optional: fills the withheld units
ORX_UNITS=rebuilt/benchmark_units_rebuilt.parquet python scripts/benchmark/evaluate_orexp.py predictions.csv
```

[`scripts/benchmark/evaluate_orexp.py`](scripts/benchmark/evaluate_orexp.py) scores a predictions file: sign AUROC and
balanced accuracy, log magnitude MAE, enantiomer-pair AUROC, diastereomer concordance and the mirror-image test.
Without the rebuild it scores the units that carry values and reports how many were skipped.

## Explorer

<https://chemai-lab.com/orexp/> searches the records in the browser: an exact structure lookup that also returns
the measured values of the mirror image and of other stereoisomers, Morgan similarity, substructure, and DOI, PMCID
or name search. Source in [`site/`](site/).

## Licence

Each record keeps its source licence and is attributed through its DOI or PMCID. Source excerpts are included only for
CC BY and CC0 articles. Code in this repository: MIT.
