"""Offline array dispatch/guard test. No quantum chemistry or experimental data."""

import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import h3_array as jobs


def sentinel(row, mode):
    return ({**row, "status": "uncomputed", "mode": mode}, [row])


class Arrays(unittest.TestCase):
    def test_identity_restart_and_collection(self):
        rows = [{"idx": str(i + 500), "order": str(i + 1), "fold": str(i % 3)} for i in range(300)]
        tags = set()
        for mode, n in jobs.SHARDS_PER_FOLD.items():
            base = {"method": "sentinel", "mode": mode, "seed": 1}
            with (tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()),
                  patch("h3_array.gate"), patch("h3_array.guarded"),
                  patch("h3_array.engine.evaluate", side_effect=sentinel) as evaluate):
                root = Path(tmp)
                for i in range(n * 3):
                    cfg, sub = jobs.partition(base, rows, i)
                    self.assertNotIn(cfg["tag"], tags)
                    tags.add(cfg["tag"])
                    jobs.compute(root, None, cfg, sub)
                jobs.collect(root, rows, base)
                self.assertEqual(jobs.read(root / "h3_conformers.csv"), rows)
                result = root / "results" / (cfg["tag"] + ".json")
                checkpoint = root / "checkpoints" / result.name
                result.unlink()
                with self.assertRaises(ValueError):
                    jobs.collect(root, rows, base)
                with self.assertRaises(ValueError):
                    jobs.compute(root, None, {**cfg, "seed": 2}, sub)
                payload = json.loads(checkpoint.read_text())
                payload["done"].pop()
                checkpoint.write_text(json.dumps(payload))
                jobs.compute(root, None, cfg, sub)
                jobs.compute(root, None, cfg, sub)
                self.assertEqual(evaluate.call_count, 301)
                jobs.collect(root, rows, base)
                with self.assertRaises(ValueError):
                    jobs.validate(result, cfg, sub[::-1], True)
                with self.assertRaises(ValueError):
                    jobs.collect(root, rows, {**base, "params": {"changed": True}})
                (root / "results" / "unexpected.json").write_text("{}")
                with self.assertRaises(ValueError):
                    jobs.collect(root, rows, base)


if __name__ == "__main__":
    unittest.main()
