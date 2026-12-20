## @file test_portable.py
# @brief Independently check finite-window entries and reject incomplete compiler comparisons.
# @author Watson
from decimal import Decimal as D
from pathlib import Path
import tempfile
import unittest

if __package__:
    from . import portable
else:
    import portable


## @brief Numerical controls and comparison inventory.
class Portable(unittest.TestCase):
    ## @brief Check an independent Cartesian Taylor expansion and a change of length unit.
    def test_entries(self):
        expected = D("0.11848681680687017165965")
        for scale in (D(".25"), D(1), D(32)):
            self.assertLess(abs(portable.entries(scale, scale / 2, scale**2) - expected), D("1e-22"))

    ## @brief The generated report must contain every positive case and every rejection.
    def test_inventory(self):
        cases = list(portable.cases())
        self.assertEqual(len(cases), 104)
        self.assertEqual(len(set(cases)), 104)
        with self.assertRaisesRegex(ValueError, "incomplete"):
            portable.score("1 0.1\n")
        with tempfile.TemporaryDirectory() as tmp:
            a, b = Path(tmp) / "a", Path(tmp) / "b"
            a.write_text('{"summary": {}, "sweep": []}')
            b.write_text(a.read_text())
            with self.assertRaisesRegex(ValueError, "distinct"):
                portable.compare_builds([a, a])
            with self.assertRaisesRegex(ValueError, "regional"):
                portable.compare_builds([a, b])
