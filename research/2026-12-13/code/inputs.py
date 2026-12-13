"""Fetch only the published tables. Check both manifests and the pinned revision."""

import os
import sys
import hashlib
from pathlib import Path

import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "scripts/benchmark"))
import common

REV = "109132a605c87e18236ff54ab0e262f9591f342e"
SEED = 20261213
DATA = Path(os.getenv("OREXP_DATA", "cache/release"))
PRED = DATA / "predictions"
CACHE = Path("cache")
OUT = Path("results")
for folder in (CACHE, OUT, Path("audit")):
    folder.mkdir(exist_ok=True)


def units():
    d = common.load(DATA / "data/orexp_benchmark_units.parquet")
    assert d.index.equals(pd.RangeIndex(len(d)))
    assert d.sign.isna().equals(d.withheld.astype(bool))
    assert not d.duplicated(["inchikey", "solvent"]).any()
    return d


def fp(chiral=False):
    return rdFingerprintGenerator.GetMorganGenerator(
        radius=2, fpSize=2048, includeChirality=chiral
    )


def fingerprints(d, chiral=False):
    gen = fp(chiral)
    return [gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in d.smiles]


def fetch():
    from huggingface_hub import HfApi, hf_hub_download, snapshot_download

    repo = "ilkhamfy/ORexp"
    kw = dict(repo_type="dataset", revision="v0.3", token=False)
    if HfApi().repo_info(repo, **kw).sha != REV:
        raise ValueError("v0.3 no longer points at the registered snapshot")
    hf_hub_download(repo, "FIELDS.md", local_dir=DATA, **kw)
    snapshot_download(
        repo,
        local_dir=DATA,
        allow_patterns=["NOTICE", "README.md", "data/*", "predictions/*"],
        **kw,
    )
    checks = []
    for sub in ("data", "predictions"):
        root = DATA / sub
        for line in (root / "SHA256SUMS.txt").read_text().splitlines():
            checksum, name = line.split()
            with (root / name).open("rb") as f:
                assert hashlib.file_digest(f, "sha256").hexdigest() == checksum, name
            checks.append((REV, sub, name, checksum))
    pd.DataFrame(checks, columns=["revision", "directory", "file", "sha256"]).to_csv(
        OUT / "inputs.csv", index=False
    )
    print("Verified", len(checks), "files")


if __name__ == "__main__":
    fetch()
