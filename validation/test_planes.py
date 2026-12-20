## @file test_planes.py
# @brief Check the independent reference for each orientation of the Gaussian square.
# @author Watson
"""The unit square has factored Cartesian moments and a known centered mass."""

from decimal import Decimal as D
import math
import unittest

if __package__:
    from . import planes
else:
    import planes


## @brief Check orientation, area normalization and validation of the expanded disk study.
class Planes(unittest.TestCase):
    ## @brief Compare direct square integration against separable Gaussian probabilities.
    def test_independent(self):
        g = tuple(map(D, (2, 0, 4, 0, 1, 1)))
        for area in (False, True):
            w = math.sqrt(math.pi) / 2 if area else 1
            expected = (math.erf((w-2)/math.sqrt(8)) + math.erf((w+2)/math.sqrt(8))) / 2
            expected *= math.erf(w/math.sqrt(2))
            for principal in (True, False):
                self.assertAlmostEqual(float(planes.square(g, principal, area)), expected, 14)

    ## @brief Verify both orientations survive an exact 90 degree rotation.
    def test_rotations(self):
        x = tuple(map(D, (3, 4, 9, 2, 5, 1)))
        y = tuple(map(D, (-4, 3, 5, -2, 9, 1)))
        for principal in (True, False):
            self.assertEqual(planes.square(x, principal), planes.square(y, principal))
        self.assertNotEqual(planes.square(x, True), planes.square(x, False))

    ## @brief Refuse missing, duplicated and nonfinite rows.
    def test_protocol(self):
        for line in ('', '2 0 0 0 0 0 0 0', '2 nan 1 1 1 1 1 1', '3 1 1 1 1 1 1 1'):
            with self.assertRaises(ValueError):
                planes.parse(line, [2])

    ## @brief Exercise all compiled region APIs together on independently projected inputs.
    def test_compiled_planes(self):
        import os
        from pathlib import Path
        if "CONJKIT_CANDIDATE" not in os.environ:
            self.skipTest("set CONJKIT_CANDIDATE to test the validation executables")
        driver = Path(os.environ["CONJKIT_CANDIDATE"]).with_name("conjkit_planes")
        cases = dict(list(planes.synthetic().items())[:4])
        result = planes.audit(driver, cases)
        self.assertEqual(len(result["summary"]), 8)
        for name, values in result["summary"].items():
            self.assertEqual(values["passed"], len(cases), name)
