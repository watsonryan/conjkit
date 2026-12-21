## @file baseline_cli.py
# @brief Check that captured CLI results repeat exactly and that one changed value is reported.
# @author Watson
"""Capture the bundled examples twice, then edit single fields in a copy."""
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import baseline

## @brief Command-line executable under test, removed from the arguments before unittest runs.
CLI = sys.argv.pop(1) if len(sys.argv) > 1 else "conjkit"


## @brief Exercise one shared capture, because each capture runs every bundled example.
class Baseline(unittest.TestCase):
    ## @brief Capture the bundled examples twice with the same executable.
    @classmethod
    def setUpClass(cls):
        ## @brief Parent of both captures and of every edited copy.
        cls.scratch = Path(tempfile.mkdtemp())
        cls.addClassCleanup(shutil.rmtree, cls.scratch)
        ## @brief First capture, never modified.
        cls.first = cls.scratch / "first"
        ## @brief Second capture from the same executable.
        cls.second = cls.scratch / "second"
        baseline.capture(CLI, cls.first)
        baseline.capture(CLI, cls.second)

    ## @brief Copy the first capture and replace one token in one captured case.
    # @param case Case file name without its suffix.
    # @param old Exact text expected once or more in that case.
    # @param new Replacement text.
    # @return Directory holding the edited copy.
    def edited(self, case, old, new):
        target = Path(tempfile.mkdtemp(dir=self.scratch)) / "copy"
        shutil.copytree(self.first, target)
        path = target / f"{case}.json"
        text = path.read_text(encoding="utf-8")
        self.assertIn(old, text)
        path.write_text(text.replace(old, new), encoding="utf-8")
        return target

    ## @brief Every listed example runs, and a second run gives the same scientific output.
    def test_repeat_capture_is_identical(self):
        names = sorted(path.stem for path in self.first.glob("*.json"))
        self.assertEqual(names, sorted(case.name for case in baseline.CASES))
        self.assertGreaterEqual(len(names), 15)
        self.assertEqual(baseline.compare(self.first, self.second), [])

    ## @brief A change in the last place of one result names its case and field.
    def test_changed_value_is_reported(self):
        changed = self.edited("screen-csv", '\\"miss_m\\":30,', '\\"miss_m\\":30.000000000000004,')
        differences = baseline.compare(self.first, changed)
        self.assertEqual(len(differences), 1)
        self.assertIn("screen-csv", differences[0])
        self.assertIn("miss_m", differences[0])
        self.assertIn("30.000000000000004", differences[0])

    ## @brief A different exit status is a difference even when the output is unchanged.
    def test_changed_exit_is_reported(self):
        changed = self.edited("screen-csv", '"exit": 0', '"exit": 4')
        differences = baseline.compare(self.first, changed)
        self.assertEqual(len(differences), 1)
        self.assertIn("exit", differences[0])

    ## @brief Release and build identity are not scientific output.
    def test_build_identity_is_ignored(self):
        changed = self.edited("screen-csv", '\\"version\\":\\"0.4.0\\"', '\\"version\\":\\"9.9.9\\"')
        self.assertEqual(baseline.compare(self.first, changed), [])

    ## @brief A case present in only one capture cannot pass silently.
    def test_missing_case_is_reported(self):
        changed = self.edited("screen-csv", '"exit": 0', '"exit": 0')
        (changed / "methods.json").unlink()
        differences = baseline.compare(self.first, changed)
        self.assertEqual(len(differences), 1)
        self.assertIn("methods", differences[0])


if __name__ == "__main__":
    unittest.main()
