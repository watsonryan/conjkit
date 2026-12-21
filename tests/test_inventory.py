## @file test_inventory.py
# @brief Check that the published test inventory matches the tests this build registers.
# @author Watson
"""Render a synthetic registration, then compare the checked-in inventory with the build."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import test_inventory

## @brief Build directory and CTest executable, removed from the arguments before unittest runs.
BUILD, CTEST = (sys.argv.pop(1), sys.argv.pop(1)) if len(sys.argv) > 2 else (None, "ctest")


## @brief Check the rendering rules once and the repository inventory once.
class TestInventory(unittest.TestCase):
    ## @brief Tests are grouped by the process label, sorted, counted and mapped from case IDs.
    def test_render_groups_sorts_and_counts(self):
        text = test_inventory.render([
            ("cli.screen", ["cli", "review_regression"]),
            ("conjkit.pc", []),
            ("conjkit.grid", ["review_regression", "f4.grid"]),
            ("conjkit.io.corpus", []),
        ])
        self.assertIn("registers 3 tests: 2 library tests and 1 process test.", text)
        library = text[text.index("## Library tests"):text.index("## Process tests")]
        self.assertLess(library.index("`conjkit.grid`"), library.index("`conjkit.pc`"))
        self.assertIn("| `conjkit.grid` | f4.grid, review_regression |", library)
        self.assertIn("| `conjkit.pc` | — |", library)
        self.assertNotIn("conjkit.io.corpus", text)
        self.assertIn("| `cli.screen` | cli, review_regression |", text)
        cases = text[text.index("## Review case labels"):]
        self.assertIn("| `f4.grid` | `conjkit.grid` |", cases)
        self.assertNotIn("review_regression` |", cases)

    ## @brief The checked-in inventory equals the one generated from this build.
    def test_published_inventory_matches_build(self):
        if BUILD is None:
            self.skipTest("pass the build directory and the ctest executable")
        published = Path(__file__).resolve().parents[1] / "docs/test_inventory.md"
        self.assertEqual(
            published.read_text(encoding="utf-8"), test_inventory.generate(BUILD, CTEST),
            "regenerate with python3 -B tools/test_inventory.py BUILD > docs/test_inventory.md")


if __name__ == "__main__":
    unittest.main()
