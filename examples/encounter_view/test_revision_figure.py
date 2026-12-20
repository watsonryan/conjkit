## @file test_revision_figure.py
# @brief Validate the printed CDM chronology against the receipt archive and local estimates.
# @author Watson
from copy import deepcopy
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile
import unittest

import history
import revision_figure as revisions
import view


## @brief Numeric formatting is independent of the optional native executables.
class RevisionLabels(unittest.TestCase):
    ## @brief Distinguish absent and zero values and never round a result through the cut.
    def test_sides(self):
        self.assertEqual(revisions.probability(None, 1.e-4), "—")
        self.assertEqual(revisions.probability(0., 1.e-4), "0")
        self.assertEqual(revisions.probability(9.999999e-5, 1.e-4), "< level")
        self.assertEqual(revisions.probability(1.e-4, 1.e-4), r"$1.0000\times 10^{-4}$")
        self.assertEqual(revisions.probability(9.9999e-5, 1.e-4), r"$9.9999\times 10^{-5}$")
        self.assertEqual(revisions.probability(0.10000003, 0.10000002), "≥ level")

    ## @brief A late receipt must never displace the current revision from the printed subset.
    def test_late(self):
        rows = [dict(revision=i, pc=None if i==1 else i*.001)
                for i in [*range(1, 13), 14, 13]]
        before = deepcopy(rows)
        first, subset = revisions.table_rows(rows, .007)
        self.assertEqual(first["revision"], 7)
        self.assertEqual([r["revision"] for r in subset], [1, 7, 14, 13])
        self.assertEqual(rows, before)


## @brief Exercise the verified history with the installed encounter viewer.
@unittest.skipUnless(os.environ.get("CONJKIT_VIEW"), "set CONJKIT_VIEW to the installed example")
class RevisionFigure(unittest.TestCase):
    ## @brief Calculate each message once without modifying receipt times.
    @classmethod
    def setUpClass(cls):
        demo = Path(__file__).with_name("demo")
        ## @brief Visible events and their receipt-ordered revisions.
        cls.fleet = history.load(demo / "history.json", os.environ["CONJKIT_VIEW"])

    ## @brief Reject missing events, mismatched current records or invalid receipt order.
    def test_join(self):
        with self.assertRaises(ValueError):
            revisions.selected(self.fleet, "unknown")
        altered = deepcopy(self.fleet)
        event = revisions.selected(altered, "TEST-1A")
        event["revisions"].reverse()
        with self.assertRaises(ValueError):
            revisions.selected(altered, "TEST-1A")
        event["revisions"].reverse()
        event["latest"] = event["revisions"][0]
        with self.assertRaises(ValueError):
            revisions.selected(altered, "TEST-1A")

    ## @brief Inspect all plotted points and the threshold crossing against the native records.
    def test_traces(self):
        event = revisions.selected(self.fleet, "TEST-1A")
        rows = event["revisions"]
        first, table = revisions.table_rows(rows, self.fleet["cut"])
        self.assertEqual(len(table), 6)
        self.assertEqual(first["revision"], 4)
        self.assertEqual(first["received"], "2024-02-27T16:30:00Z")
        fig = view.plt.figure(figsize=(7.16, 6.7))
        self.addCleanup(view.plt.close, fig)
        axes = revisions.traces(fig, rows, self.fleet["cut"])
        for axis, key in zip([*axes, axes[-1]], ["pc", "miss_m", "sigma_major_m", "sigma_minor_m"]):
            points = [r[key] for r in rows]
            if key == "pc":
                points = [math.log10(v) for v in points]
            self.assertTrue(any(list(line.get_xdata()) == [-57.5, -45.5, -30.5, -19.5, -7.5, -.5]
                                and list(line.get_ydata()) == points for line in axis.lines))
            self.assertEqual(axis.get_xlim(), axes[0].get_xlim())

    ## @brief Reprint a verified snapshot and preserve all receipt values at full precision.
    def test_export(self):
        with tempfile.TemporaryDirectory() as temp:
            source, root = Path(temp)/"review.json", Path(temp)/"print"
            source.write_text(json.dumps(dict(fleet=self.fleet)), encoding="utf-8")
            digest = hashlib.sha256(source.read_bytes()).hexdigest()
            with self.assertRaises(ValueError):
                revisions.render(source, "0"*64, "TEST-1A", root)
            self.assertFalse(root.exists())
            revisions.render(source, digest, "TEST-1A", root)
            self.assertTrue((root/"revisions.pdf").read_bytes().startswith(b"%PDF"))
            self.assertEqual(int.from_bytes((root/"revisions.png").read_bytes()[16:20], "big"), 4296)
            self.assertIn("TEST-1A-06", (root/"revisions.txt").read_text(encoding="utf-8"))
            with (root/"revisions.csv").open(encoding="utf-8", newline="") as stream:
                printed = list(csv.DictReader(stream))
            rows = revisions.selected(self.fleet, "TEST-1A")["revisions"]
            self.assertEqual(len(printed), len(rows))
            for got, expected in zip(printed, rows):
                self.assertEqual(got["message_id"], expected["message_id"])
                self.assertEqual(got["received"], expected["received"])
                for key in ("pc", "miss_m", "sigma_major_m", "sigma_minor_m"):
                    self.assertEqual(float(got[key]), expected[key])
            with self.assertRaises(ValueError):
                revisions.render(source, digest, "TEST-1A", root)
