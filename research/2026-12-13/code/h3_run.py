"""Run a frozen prefix of the sample, resuming completed units, including failures."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
from time import perf_counter

import h3_engine as h3
from h3_gate import atomic, guarded, read, table


def run(sample, out, limit, workers, checkpoint):
    cfg = guarded(sample, "pilot", out)
    rows = read(sample)[:limit]
    if limit != len(rows) or limit < 1 or not 1 <= workers <= 3:
        raise ValueError("use a prefix within 1..300 and 1..3 workers")
    cfg["runner_sha256"] = h3.sha(__file__)
    done = []
    if checkpoint.exists():
        state = json.loads(checkpoint.read_text())
        done = state["done"]
        if state["config"] != cfg or len(done) > limit:
            raise ValueError("incompatible resume")
        if [u["idx"] for u, c in done] != [r["idx"] for r in rows[:len(done)]]:
            raise ValueError("wrong resume order")
    if limit > 5 and len(done) < 5:
        raise ValueError("time the first five before extending the run")
    start = perf_counter()
    with ProcessPoolExecutor(workers) as pool:
        for unit, conf in pool.map(h3.evaluate, rows[len(done):]):
            done.append((unit, conf))
            atomic(checkpoint, json.dumps(dict(config=cfg, done=done), allow_nan=False))
            print(len(done), unit["idx"], unit["status"], unit["n_conf"],
                  round(unit["wall_s"], 2), round(perf_counter() - start, 2), flush=True)
            if len(done) == 5:
                table(out / "h3_first_five.csv", [u for u, _ in done])
    table(out / "h3_units.csv", [u for u, _ in done])
    table(out / "h3_conformers.csv", [c for _, confs in done for c in confs])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sample", type=Path, default=Path("cache/sample.csv"))
    p.add_argument("--out", type=Path, default=Path("results"))
    p.add_argument("--limit", type=int, default=5)
    p.add_argument("--workers", type=int, default=3)
    p.add_argument("--checkpoint", type=Path, default=Path("cache/h3_vm.json"))
    args = p.parse_args()
    run(args.sample, args.out, args.limit, args.workers, args.checkpoint)
