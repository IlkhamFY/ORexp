"""Audit identities, units, weights and timing without experimental test labels."""

import argparse
import json
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path

from h3_engine import SOLVENTS, sha
from h3_gate import SAMPLE_SHA256, atomic, read


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def close(a, b):
    return math.isclose(float(a), float(b), rel_tol=1e-9, abs_tol=1e-9)


def audit(sample, folder):
    require(sha(sample) == SAMPLE_SHA256, "sample digest")
    solvents = {**SOLVENTS, "ethanol": "ethanol"}
    units = read(folder / "h3_units.csv")
    confs = read(folder / "h3_conformers.csv")
    cohort = read(sample)[:len(units)]
    require(len(units) == len(cohort) > 0, "unexpected number of rows")
    by_id = defaultdict(list)
    for conf in confs:
        by_id[conf["idx"]].append(conf)
    require(not set(by_id).difference(u["idx"] for u in units), "unknown conformer")
    for row, unit in zip(cohort, units, strict=True):
        idx = row["idx"]
        require(all(unit[k] == row[k] for k in ("idx", "order")), "incorrect order")
        require(unit["alpb"] == solvents.get(row["solvent"].lower(), "gas"), idx)
        require(close(unit["kelvin"], 273.15 + float(row["T"] or 25)), idx)
        starts = by_id[idx]
        require(len(starts) == len({c["conf"] for c in starts}) == int(unit["n_start"]), idx)
        if unit["status"] != "ok":
            require(not unit["alpha"], idx)
            continue
        good = sorted((c for c in starts if c["status"] == "ok"), key=lambda c: float(c["energy_hartree"]))
        require(len(good) == int(unit["n_conf"]) > 0, idx)
        a = [float(c["alpha"]) for c in good]
        w = [float(c["weight"]) for c in good]
        require(close(sum(w), 1) and min(w) > 0, idx)
        for c, weight in zip(good, w, strict=True):
            de = (float(c["energy_hartree"]) - float(good[0]["energy_hartree"])) * 627.509474
            require(float(c["nm"]) == 589.3 and close(c["delta_kcal"], de) and de <= 3, idx)
            require(close(weight/w[0], math.exp(-de/(.00198720425864*float(unit["kelvin"])))), idx)
        alpha = sum(x*p for x, p in zip(a, w, strict=True))
        abs_mean = sum(abs(x)*p for x, p in zip(a, w, strict=True))
        require(close(unit["alpha"], alpha) and close(unit["alpha_minimum"], a[0]), idx)
        require(close(unit["alpha_abs_mean"], abs_mean) and close(unit["max_weight"], w[0]), idx)
        require(not abs_mean or close(unit["cancellation"], 1 - abs(alpha)/abs_mean), idx)
        require(int(unit["flip"]) == int(min(a) < 0 < max(a)), idx)
    valid = [u for u in units if u["status"] == "ok"]
    wall = [float(u["wall_s"]) for u in units]
    return {
        "attempted": len(units),
        "unit_status": Counter(u["status"] for u in units),
        "conformer_status": Counter(c["status"] for c in confs),
        "starts": len(confs),
        "prescreen": Counter(u["prescreen"] for u in units),
        "temperature_default": sum(not r["T"] for r in cohort),
        "alpb": Counter(u["alpb"] for u in units),
        "retained_per_valid_unit": Counter(u["n_conf"] for u in valid),
        "both_signs": sum(int(u["flip"]) for u in valid),
        "mean_opposes_minimum": sum(float(u["alpha"])*float(u["alpha_minimum"]) < 0 for u in valid),
        "cancellation_ge_half": sum(float(u["cancellation"] or 0) >= .5 for u in valid),
        "abs_alpha_lt_10": sum(abs(float(u["alpha"])) < 10 for u in valid),
        "abs_alpha_ge_50": sum(abs(float(u["alpha"])) >= 50 for u in valid),
        "worker_wall_s": {"sum": sum(wall), "mean": statistics.mean(wall),
                          "median": statistics.median(wall), "max": max(wall)},
        "first_5_worker_wall_s": wall[:5],
        "seconds_per_stage_summed": {k: sum(float(c.get(k) or 0) for c in confs)
                                     for k in ("geom_s", "resp_s")},
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sample", type=Path, default=Path("cache/sample.csv"))
    p.add_argument("--out", type=Path, default=Path("results"))
    args = p.parse_args()
    summary = json.dumps(audit(args.sample, args.out), indent=2)
    print(summary)
    atomic(args.out / "h3_qc.json", summary + "\n")
