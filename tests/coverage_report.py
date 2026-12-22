## @file coverage_report.py
# @brief Check the grouping and formatting of the line coverage report on a synthetic export.
# @author Watson
"""Library sources are grouped by domain. Tests, examples and dependencies are left out."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import coverage


## @brief Build the part of an llvm-cov export that the report reads.
# @param root Repository root that prefixes every file name.
# @param files Covered and total line counts keyed by repository-relative path.
# @return Export document with one file entry per path.
def export(root, files):
    entries = [dict(filename=str(root / name), summary=dict(lines=dict(covered=done, count=total)))
               for name, (done, total) in files.items()]
    return dict(data=[dict(files=entries)])


## @brief Exercise the grouping, the exclusions and the rendered table.
class CoverageReport(unittest.TestCase):
    ## @brief Sum each domain separately and keep the tool apart from its host adapters.
    def test_domains_are_summed(self):
        root = Path("/work/conjkit")
        rows = coverage.summarize(export(root, {
            "probability/planar/pc.cpp": (80, 100),
            "probability/include/conjkit/pc.hpp": (10, 10),
            "io/src/xml.cpp": (30, 60),
            "apps/case_io/read.cpp": (5, 50),
            "apps/conjkit/main.cpp": (20, 40),
            "core/numerics/vec3.hpp": (7, 7),
        }), root)
        self.assertEqual(rows, [("apps/case_io", 5, 50), ("apps/conjkit", 20, 40), ("core", 7, 7),
                                ("io", 30, 60), ("probability", 90, 110)])

    ## @brief Leave out tests, examples, validation drivers, fuzz harnesses and other trees.
    def test_only_shipped_sources_count(self):
        root = Path("/work/conjkit")
        rows = coverage.summarize(export(root, {
            "tests/pc.cpp": (1, 2), "examples/replay.cpp": (1, 2), "validation/sweep.cpp": (1, 2),
            "fuzz/decoders.cpp": (1, 2), "io/tests/products.cpp": (1, 2),
            "build/presets/coverage/_deps/yaml/src/parser.cpp": (1, 2),
            "study/execution.cpp": (3, 4),
        }), root)
        rows += coverage.summarize(export(Path("/usr/include"), {"c++/v1/vector": (9, 9)}), root)
        self.assertEqual(rows, [("study", 3, 4)])

    ## @brief Render one row per domain and a total, with one decimal of a percent.
    def test_table(self):
        text = coverage.table([("io", 30, 60), ("probability", 90, 110)])
        self.assertEqual(text.splitlines(), [
            "| Directory | Lines covered | Lines | Coverage |",
            "| --- | ---: | ---: | ---: |",
            "| `io` | 30 | 60 | 50.0% |",
            "| `probability` | 90 | 110 | 81.8% |",
            "| Total | 120 | 170 | 70.6% |",
        ])
        self.assertIn("| Total | 0 | 0 | — |", coverage.table([]))


if __name__ == "__main__":
    unittest.main()
