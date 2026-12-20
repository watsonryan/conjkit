## @file test_history_figure.py
# @brief Check the figure against complete signed-impulse grids and trusted offline receipts.
# @author Watson
from copy import deepcopy
import csv
import hashlib
import json
import os
from pathlib import Path
import tempfile
import unittest

import history
import history_figure as hf
import maneuver
import review


## @brief Synthetic products from the installed viewer example.
DEMO = Path(__file__).with_name("demo")


## @brief Check the plot and numeric export against each native screen.
@unittest.skipUnless(os.environ.get("CONJKIT_VIEW") and os.environ.get("CONJKIT_MANEUVER"),
                     "set CONJKIT_VIEW and CONJKIT_MANEUVER to installed examples")
class HistoryFigure(unittest.TestCase):
    ## @brief Calculate the public example once and keep the native rows intact.
    @classmethod
    def setUpClass(cls):
        ## @brief Receipt-qualified event list at noon.
        cls.fleet = history.load(DEMO / "history.json", os.environ["CONJKIT_VIEW"])
        ## @brief Coast and 60 generated impulse trials.
        cls.plan = maneuver.load(DEMO / "plan.json", os.environ["CONJKIT_MANEUVER"])
        review.schedule(cls.fleet, cls.plan)

    ## @brief Every marker must represent the matching signed impulse, lead and object.
    def test_grid(self):
        trial = hf.focus(self.plan, 14400., -.075)
        grid = hf.categories(self.plan)
        self.assertEqual(grid.shape, (3, 6, 10))
        for index, row in enumerate(self.plan["candidates"]):
            i, j = divmod(index, 10)
            for k, screen in enumerate(row["screens"]):
                above = screen["pc"] >= 1e-4
                self.assertEqual(grid[k, i, j], (1 if k == 0 else 2) if above else 0)
        self.assertEqual(list(grid[:, 3, 0]), [0, 2, 0])
        self.assertEqual(trial["screens"][1]["object"], "TEST-11")
        self.assertAlmostEqual(trial["screens"][1]["pc"], .181721121, places=8)
        self.assertEqual(hf.counts(self.plan), (24, 14, 10, 8, 4, 8))
        self.assertEqual(trial["review_utc"], "2024-02-28T16:30:00Z")
        self.assertEqual(trial["expires"], "2024-02-28T17:15:00Z")
        self.assertEqual(trial["burn_utc"], "2024-02-28T20:00:00Z")

    ## @brief Prevent incomplete grids, altered crossings or an unobserved selection.
    def test_reject(self):
        for change in (lambda p: p["candidates"].pop(),
                       lambda p: p["candidates"].reverse(),
                       lambda p: p["candidates"][0]["screens"][1].update(introduced=False),
                       lambda p: p["candidates"][0]["screens"][0].update(pc=0.)):
            plan = deepcopy(self.plan)
            change(plan)
            with self.assertRaises(ValueError):
                hf.focus(plan, 14400., -.075)
        with self.assertRaises(ValueError):
            hf.focus(self.plan, 14399., -.075)

    ## @brief A stale cutoff changes timing evidence independently of the trial estimates.
    def test_stale(self):
        later = dict(self.fleet, as_of="2024-02-28T17:15:00Z")
        plan = deepcopy(self.plan)
        review.schedule(later, plan)
        trial = hf.focus(plan, 14400., -.075)
        self.assertFalse(trial["current"])
        self.assertEqual(hf.counts(plan), (24, 14, 10, 4, 0, 0))
        self.assertIn("stale", hf.caption(later, plan, trial))
        self.assertEqual(trial["screens"], self.plan["candidates"][30]["screens"])

    ## @brief Check the offline digest gate, publication size and lossless screen inventory.
    def test_export(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source, dest = root / "review.json", root / "print"
            source.write_text(json.dumps(dict(fleet=self.fleet, plan=self.plan)), encoding="utf-8")
            with self.assertRaises(ValueError):
                hf.render(source, "0"*64, 14400., -.075, dest)
            self.assertFalse(dest.exists())
            digest = hashlib.sha256(source.read_bytes()).hexdigest()
            hf.render(source, digest, 14400., -.075, dest)
            self.assertTrue((dest / "history.pdf").read_bytes().startswith(b"%PDF"))
            png = (dest / "history.png").read_bytes()
            self.assertEqual(int.from_bytes(png[16:20], "big"), 4296)
            with (dest / "history.csv").open(encoding="utf-8", newline="") as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows), 183)
            for i, row in enumerate([self.plan["coast"]] + self.plan["candidates"]):
                for j, screen in enumerate(row["screens"]):
                    got = rows[i * 3 + j]
                    self.assertEqual(got["secondary"], screen["object"])
                    self.assertEqual(float(got["dv_mps"]), row["dv_mps"])
                    for name in ("pc", "miss_m", "tca_s"):
                        self.assertEqual(float(got[name]), screen[name])
            caption = (dest / "history.txt").read_text(encoding="utf-8")
            for term in ("synthetic", "14", "frozen", "17:15", "TEST-11", "0.181721"):
                self.assertIn(term, caption.lower() if term.islower() else caption)


## @brief Avoid implying equality at the review level after rounding.
class ThresholdDisplay(unittest.TestCase):
    ## @brief Compare printed labels and caption values with the inclusive native comparison.
    def test_rounding(self):
        self.assertEqual(hf.probability(9.9999e-5, 1e-4), "< level")
        self.assertEqual(hf.probability(1e-4, 1e-4), "$10^{-4}$")
        self.assertEqual(hf.probability(0.10000003, 0.10000002), "≥ level")
        self.assertLess(float(hf.probability(9.9999999e-5, 1e-4, False)), 1e-4)
