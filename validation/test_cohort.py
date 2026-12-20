## @file test_cohort.py
# @brief Check that long studies resume safely and pool only disjoint complete batches.
# @author Watson
"""Exercise cached studies using an offline synthetic provider message."""
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

if __package__:
    from . import cohort
else:
    import cohort


## @brief Verify workload identities and aggregate statistics.
class Cohort(unittest.TestCase):
    ## @brief Check exact partitioning and disjoint stream keys across all supported rows.
    def test_plan(self):
        self.assertEqual(cohort.batches(7, 25, 10), [(0, 10, 0x434A4B020007),
                         (1, 10, 0x434A4B030007), (2, 5, 0x434A4B040007)])
        keys = {k for i in range(2, 55) for _, _, k in cohort.batches(i, 20000000000)}
        self.assertEqual(len(keys), 53 * 1000)
        for n in (0, 2**35):
            with self.assertRaises(ValueError):
                cohort.batches(7, n)

    ## @brief Replay the same checkpoint, reject mutations, gaps and duplicate draws.
    def test_resume(self):
        if "CONJKIT_CANDIDATE" not in os.environ:
            self.skipTest("set CONJKIT_CANDIDATE for the native study")
        driver = Path(os.environ["CONJKIT_CANDIDATE"]).resolve().with_name("conjkit_orbital")
        root = Path(__file__).resolve().parents[1]
        data = (root/"examples/synthetic.cdm").read_bytes().replace(
            b"TCA =", b"COMMENT HBR = 60 [m]\nTCA =", 1)
        tasks = cohort.batches(2, 8192, 4096)
        with TemporaryDirectory() as tmp:
            args = (driver, cohort.compare.digest(driver.read_bytes()), Path(tmp), 2, "SYNTHETIC-001", data)
            blocks = [cohort.block(*args, task) for task in tasks]
            self.assertEqual(blocks[0], cohort.block(*args, tasks[0]))
            result = cohort.pool(driver, tasks, blocks)
            # Use the same predeclared 8,192 counter indices in every order.
            resumed = [cohort.block(*args, task) for task in reversed(tasks)]
            self.assertEqual(result, cohort.pool(driver, tasks, resumed))
            with TemporaryDirectory() as other:
                fresh = (*args[:2], Path(other), *args[3:])
                reversed_batches = [cohort.block(*fresh, task) for task in reversed(tasks)]
                self.assertEqual(resumed, reversed_batches)
                self.assertEqual(result, cohort.pool(driver, tasks, reversed_batches))
            self.assertEqual(result["counts"], [sum(a["counts"][0] for _, a in blocks), 8192])
            self.assertTrue(result["central"][0] < result["stages"][0] < result["central"][1])
            for bad in (blocks[:1], blocks + blocks, [blocks[0]] * 2):
                with self.assertRaises(ValueError):
                    cohort.pool(driver, tasks, bad)
            with self.assertRaises(ValueError):
                cohort.block(driver, "different", *args[2:], tasks[0])
            for p in Path(tmp).glob("*.json"):
                raw = json.loads(p.read_bytes())
                raw["output"] += "0"
                p.write_text(json.dumps(raw))
            with self.assertRaises(ValueError):
                cohort.block(*args, tasks[0])
