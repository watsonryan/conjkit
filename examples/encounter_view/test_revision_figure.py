## @file test_revision_figure.py
# @brief Validate the printed CDM chronology against the receipt archive and local estimates.
# @author Watson
from copy import deepcopy
import math
import os
from pathlib import Path
import tempfile
import unittest

import history
import maneuver
import review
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

    ## @brief A late receipt must never displace the current revision from the printed subset.
    def test_late(self):
        rows = [dict(revision=i, pc=None if i==1 else i*.001)
                for i in [*range(1, 13), 14, 13]]
        before = deepcopy(rows)
        first, subset = revisions.table_rows(rows, .007)
        self.assertEqual(first["revision"], 7)
        self.assertEqual([r["revision"] for r in subset], [1, 7, 14, 13])
        self.assertEqual(rows, before)


## @brief Exercise the verified history with the installed C++ examples.
@unittest.skipUnless(os.environ.get("CONJKIT_VIEW") and os.environ.get("CONJKIT_MANEUVER"),
                     "requires both installed examples")
class RevisionFigure(unittest.TestCase):
    ## @brief Reuse the original plan and messages without modifying receipt times.
    @classmethod
    def setUpClass(cls):
        demo = Path(__file__).with_name("demo")
        ## @brief Visible events and their receipt-ordered revisions.
        cls.fleet = history.load(demo / "history.json", os.environ["CONJKIT_VIEW"])
        ## @brief Maneuver archive associated with the current revision.
        cls.plan = maneuver.load(demo / "plan.json", os.environ["CONJKIT_MANEUVER"])
        review.schedule(cls.fleet, cls.plan)

    ## @brief Reject a wrong plan or receipt order before plotting.
    def test_join(self):
        with self.assertRaises(ValueError):
            revisions.selected(self.fleet, dict(self.plan, message_id="other"))
        altered = deepcopy(self.fleet)
        revisions.selected(altered, self.plan)["revisions"].reverse()
        with self.assertRaises(ValueError):
            revisions.selected(altered, self.plan)

    ## @brief Inspect all plotted points and the threshold crossing against the native records.
    def test_traces(self):
        event = revisions.selected(self.fleet, self.plan)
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

    ## @brief Publish the focused revision figure once at double-column width.
    def test_export(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            revisions.export(self.fleet, self.plan, root)
            self.assertTrue((root/"revisions.pdf").read_bytes().startswith(b"%PDF"))
            self.assertEqual(int.from_bytes((root/"revisions.png").read_bytes()[16:20], "big"), 4296)
            self.assertIn("TEST-1A-06", (root/"revisions.txt").read_text(encoding="utf-8"))
            with self.assertRaises(ValueError):
                revisions.export(self.fleet, self.plan, root)
