"""One array per mode. Task-local validation, atomic restart and strict collection."""

import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path

import h3_engine as engine
from h3_gate import atomic, config, gate, guarded, read, table

SHARDS_PER_FOLD = {"pilot": 1, "search": 4, "response": 12}


def partition(base, rows, task):
    mode = base["mode"]
    n = SHARDS_PER_FOLD[mode]
    if not 0 <= task < 3 * n:
        raise ValueError(f"expected --task 0..{3*n-1} for {mode}")
    fold, shard = divmod(task, n)
    subset = [r for r in rows if int(r["fold"]) == fold][shard::n]
    if not subset:
        raise ValueError("empty partition")
    tag = (f"{base['method']}_{mode}_article_r0_s{base['seed']}_"
           f"f{fold}_sh{shard:02d}of{n:02d}_t{task:02d}")
    cfg = {**base, "fold": fold, "shard": shard, "n_shards": n, "task": task,
           "tag": tag, "array_sha256": engine.sha(__file__)}
    cfg["config_sha256"] = hashlib.sha256(json.dumps(cfg, sort_keys=True).encode()).hexdigest()
    return cfg, subset


def validate(path, cfg, rows, complete):
    record = json.loads(path.read_text())
    if record["config"] != cfg:
        raise ValueError(f"{path}: refusing mismatched configuration")
    data = record["done"]
    if len(data) > len(rows) or (complete and len(data) != len(rows)):
        raise ValueError(f"{path}: unexpected number of rows")
    for (unit, confs), expected in zip(data, rows[:len(data)], strict=True):
        if any(r[k] != expected[k] for k in ("idx", "order") for r in [unit, *confs]):
            raise ValueError(f"{path}: wrong indices or order")
    return data


def compute(root, sample, cfg, rows):
    # Unlike the two-stage VM calculation, include all measured ALPB solvents here.
    engine.SOLVENTS["ethanol"] = "ethanol"
    tag = cfg["tag"]
    folder = root / "references" / tag
    checkpoint = root / "checkpoints" / f"{tag}.json"
    result = root / "results" / f"{tag}.json"
    checkpoint.parent.mkdir(parents=True, exist_ok=True)
    with checkpoint.with_suffix(".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        data = validate(checkpoint, cfg, rows, False) if checkpoint.exists() else []
        if not (folder / "h3_gate.json").exists():
            gate(sample, cfg["mode"], folder)
        guarded(sample, cfg["mode"], folder)
        if result.exists():
            validate(result, cfg, rows, True)
            return
        for row in rows[len(data):]:
            unit, confs = engine.evaluate(row, cfg["mode"])
            data.append((unit, confs))
            atomic(checkpoint, json.dumps({"config": cfg, "done": data}, allow_nan=False))
            print(tag, len(data), len(rows), unit["idx"], unit["status"], flush=True)
        atomic(result, checkpoint.read_text())


def collect(root, rows, base):
    total = 3 * SHARDS_PER_FOLD[base["mode"]]
    tasks = [partition(base, rows, i) for i in range(total)]
    expected = {root / "results" / f"{cfg['tag']}.json" for cfg, _ in tasks}
    actual = set((root / "results").glob("*.json"))
    if len(actual) != total or actual != expected or len({p.resolve() for p in actual}) != total:
        raise ValueError(f"expected {total} distinct results; missing={expected-actual}, extra={actual-expected}")
    all_data = []
    for cfg, subset in tasks:
        path = root / "results" / f"{cfg['tag']}.json"
        all_data.extend(validate(path, cfg, subset, True))
    all_data.sort(key=lambda pair: int(pair[0]["order"]))
    if ([u["idx"] for u, _ in all_data] != [r["idx"] for r in rows]
            or len({r["idx"] for r in rows}) != len(rows)):
        raise ValueError("expected each sampled index once")
    table(root / "h3_units.csv", [u for u, _ in all_data])
    table(root / "h3_conformers.csv", [c for _, confs in all_data for c in confs])
    print(root, total, "tasks", len(rows), "attempted", sum(u["status"] == "ok" for u, _ in all_data), "valid")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sample", type=Path, default=Path("cache/sample.csv"))
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--mode", choices=tuple(SHARDS_PER_FOLD), required=True)
    action = p.add_mutually_exclusive_group(required=True)
    action.add_argument("--task", type=int)
    action.add_argument("--collect", action="store_true")
    args = p.parse_args()
    base = config(args.sample, args.mode)
    rows = read(args.sample)
    root = args.root / args.mode
    if args.collect:
        collect(root, rows, base)
    else:
        n = SHARDS_PER_FOLD[args.mode]
        if int(os.getenv("SLURM_ARRAY_TASK_COUNT", 3*n)) != 3*n:
            raise ValueError("wrong array size")
        compute(root, args.sample, *partition(base, rows, args.task))
