"""Complete ALPB for the seven ethanol rows omitted from the xTB 6.7.1 help list.

Use only the manifest and prior calculation checkpoint. Preserve the original
gas-phase control rows, including their conformer data. Never inspect labels.
"""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import h3_engine as engine
import h3_run
from h3_gate import atomic, guarded, read, table


def complete(row):
    engine.SOLVENTS["ethanol"] = "ethanol"
    return engine.evaluate(row)


def finish(sample, folder, checkpoint):
    cfg = guarded(sample, "pilot", folder)
    cfg["runner_sha256"] = engine.sha(h3_run.__file__)
    original = json.loads(checkpoint.read_text())
    ordered = original["done"]
    manifest = read(sample)
    if (cfg != original["config"]
            or [u["idx"] for u, _ in ordered] != [r["idx"] for r in manifest]):
        raise ValueError("require the complete, ordered VM checkpoint")
    positions = [i for i, row in enumerate(manifest) if row["solvent"] == "ethanol"]
    if len(positions) != 7 or not all(ordered[i][0]["alpb"] == "gas" for i in positions):
        raise ValueError("unexpected solvent coverage")
    table(folder / "h3_ethanol_gas.csv", [ordered[i][0] for i in positions])
    table(folder / "h3_ethanol_gas_conformers.csv", [c for i in positions for c in ordered[i][1]])
    cfg.update(ethanol_sha256=engine.sha(__file__), vm_sha256=engine.sha(checkpoint))
    progress = checkpoint.with_name("h3_ethanol.json")
    done = []
    if progress.exists():
        state = json.loads(progress.read_text())
        done = state["done"]
        if (cfg != state["config"] or [u["idx"] for u, _ in done]
                != [manifest[i]["idx"] for i in positions[:len(done)]]):
            raise ValueError("different solvent run or configuration")
    with ProcessPoolExecutor(3) as pool:
        for unit, conf in pool.map(complete, [manifest[i] for i in positions[len(done):]]):
            done.append((unit, conf))
            atomic(progress, json.dumps({"config": cfg, "done": done}, allow_nan=False))
            print(unit["idx"], unit["alpb"], unit["status"], unit["wall_s"], flush=True)
    for i, result in zip(positions, done, strict=True):
        ordered[i] = result
    table(folder / "h3_units.csv", [u for u, _ in ordered])
    table(folder / "h3_conformers.csv", [c for _, confs in ordered for c in confs])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sample", type=Path, default=Path("cache/sample.csv"))
    p.add_argument("--out", type=Path, default=Path("results"))
    p.add_argument("--checkpoint", type=Path, default=Path("cache/h3_vm.json"))
    args = p.parse_args()
    finish(args.sample, args.out, args.checkpoint)
