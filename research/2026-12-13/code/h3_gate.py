"""Shared guard for VM and Nibi. Never orient the predictions using outcomes."""

import argparse
import csv
import json
import os
import platform
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase

import h3_engine as h3

REF = Path(__file__).with_name("h3_references.csv")
SAMPLE_SHA256 = "ac6785a0b2a352b31cdfbd8a58fec7830eef13850d027f955dc72815365935af"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def atomic(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    tmp.write_text(text)
    tmp.replace(path)


def table(path, rows):
    import io
    f = io.StringIO()
    fields = dict.fromkeys(k for row in rows for k in row)
    writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    atomic(path, f.getvalue())


def config(sample, mode):
    if h3.sha(sample) != SAMPLE_SHA256:
        raise ValueError("expected the locked sample, including row order")
    return dict(
        method="stddft_xtb", mode=mode, params=h3.MODES[mode], split="article_r0_f012",
        seed=h3.SEED, sample_sha256=SAMPLE_SHA256, references_sha256=h3.sha(REF),
        engine_sha256=h3.sha(h3.__file__), guard_sha256=h3.sha(__file__),
        hashes={name: h3.sha(h3.BIN / name) for name in h3.FILES},
        rdkit=rdBase.rdkitVersion, numpy=np.__version__, python=platform.python_version(),
    )


def gate(sample, mode, folder, check_source=None):
    cfg = config(sample, mode)
    test = read(sample)
    refs = read(REF)
    key = lambda r: Chem.MolToInchiKey(Chem.MolFromSmiles(r["smiles"]))[:14]
    if ({key(r) for r in test} & {key(r) for r in refs}
            or {r["article"] for r in test} & {r["pmcid"] for r in refs}
            or len({key(r) for r in refs}) != 6):
        raise ValueError("reference independence")
    if check_source:
        import pandas as pd
        d = pd.read_parquet(check_source).set_index("record_id")
        for row in refs:
            r = d.loc[row["record_id"]]
            if (r.tier != "A" or r.licence != "CC BY" or r.wavelength_nm != 589
                    or r.value_deg != float(row["value_deg"]) or r.temperature_C != float(row["T"])
                    or any(r[k] != row[k] for k in ("pmcid", "doi", "source_part", "compound_label",
                                                    "smiles", "solvent"))):
                raise ValueError(row["record_id"])
    units, confs = [], []
    for i, r in enumerate(refs):
        unit, conf = h3.evaluate(dict(r, order=i+1, idx=r["record_id"]), mode, verify=True)
        correct = unit["status"] == "ok" and unit["alpha"] * float(r["value_deg"]) > 0
        print(r["record_id"], unit["status"], r["value_deg"], unit["alpha"], correct, flush=True)
        units.append(dict(**r, **unit, matched=correct))
        confs += conf
    n_ok = sum(r["matched"] for r in units)
    both = len({np.sign(r["alpha"]) for r in units if r["matched"]}) == 2
    passed = (n_ok > len(refs) / 2 and n_ok >= 3 and both
              and all(r["status"] == "ok" for r in units))
    table(folder / "h3_references.csv", units)
    table(folder / "h3_reference_conformers.csv", confs)
    result = dict(config=cfg, matches=n_ok, passed=passed)
    atomic(folder / "h3_gate.json", json.dumps(result, indent=2) + "\n")
    if not passed:
        raise ValueError("reference validation failed, do not score")


def guarded(sample, mode, folder):
    cfg = config(sample, mode)
    check = json.loads((folder / "h3_gate.json").read_text())
    if not check["passed"] or check["config"] != cfg:
        raise ValueError("no passing reference panel for this exact configuration")
    return cfg


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sample", type=Path, default=Path("cache/sample.csv"))
    p.add_argument("--out", type=Path, default=Path("results"))
    p.add_argument("--source", type=Path, help="ORexp commercial parquet for exact reference checks")
    p.add_argument("--mode", choices=h3.MODES, default="pilot")
    args = p.parse_args()
    gate(args.sample, args.mode, args.out, args.source)
