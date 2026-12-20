## @file test_execution.py
# @brief Independent reader checks for planned, measured and historical execution links.
# @author Watson
from copy import deepcopy
import os
from pathlib import Path
import unittest
from unittest.mock import patch

import saved_study as saved
import view


## @brief Check command lineage apart from the outer file hashes.
class Execution(unittest.TestCase):
    ## @brief A synthetic measured trajectory has exact large IDs and two restored contacts.
    def test_measurement(self):
        root = Path(os.environ.get("CONJKIT_SAVED_STUDIES", "")) / "post"
        if not root.is_dir():
            self.skipTest("provide a recorded post.yaml case")
        run = saved.load(root, saved.digest((root / "checksums.json").read_bytes()))
        with view.mpl.rc_context():
            view.style()
            figures = list(saved.figures(run))
            self.assertEqual(len(figures), 1)
            _, figure = figures[0]
            self.addCleanup(view.plt.close, figure)
            view.preflight(figure)
            marks = [t.get_text() for t in figure.texts]
            for label in ("vs. burn_A", "vs. coast", "Reconstructed", "Planned"):
                self.assertEqual(marks.count(label), 2, label)
        page = saved.page(run, [])
        self.assertIn("9007199254740993", page)
        self.assertIn("Reconstructed trajectory", page)
        if "key_revision" in run["manifest"]["resolved"]:
            self.assertIn("Residual uncertainty and trajectory support", page)
            altered = deepcopy(run)
            first = altered["coverage"]["geometry"][0]["visits"][0]
            first["minimum_lo_ns"] = str(int(first["minimum_lo_ns"])-1)
            with self.assertRaisesRegex(ValueError, "visit scope"):
                saved.reconcile(altered)
        self.assertIn("2 new visits", page)
        self.assertIn("1 removed visit", page)
        manifest = run["manifest"]
        model = manifest["resolved"]
        execution = model["scenarios"][-1]["execution"]
        for key, value in (("command_id", "0"), ("command_id", "18446744073709551616"),
                           ("object_id", "3"), ("plan", "0"*64), ("measurement", "b"*64),
                           ("epoch_ns", "1"), ("created_ns", "1")):
            with self.subTest(key=key, value=value), patch.dict(execution, {key: value}), self.assertRaises(ValueError):
                saved.verify_archive(manifest, int(model["cutoff_ns"]))
        for mode in ("pre_execution", "unknown"):
            with self.subTest(mode=mode), patch.dict(model, workflow=mode), self.assertRaisesRegex(ValueError, "workflow"):
                saved.verify_archive(manifest, int(model["cutoff_ns"]))
