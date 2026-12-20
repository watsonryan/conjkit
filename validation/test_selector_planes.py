## @file test_selector_planes.py
# @brief Check the independent shared-density selector plane audit and failure handling.
# @author Watson
import contextlib
from decimal import Decimal, localcontext
import io
import json
import math
from pathlib import Path
import tempfile
import unittest

if __package__:
    from . import selector_planes as study
else:
    import selector_planes as study


## @brief Two ordered density responses, including unused velocity fields with both legal units.
MESSAGE = b"""OBJECT = OBJECT1
COMMENT DCP Density Forecast Uncertainty = .5
COMMENT DCP Sensitivity Vector RTN Pos = 2 0 0 [m]
COMMENT DCP Sensitivity Vector RTN Vel = 1 2 3 [m/sec]
OBJECT = OBJECT2
COMMENT DCP Density Forecast Uncertainty = .25
COMMENT DCP Sensitivity Vector RTN Pos = 8 0 0 [m]
COMMENT DCP Sensitivity Vector RTN Vel = -1 -2 -3 [m/s]
"""


## @brief Test shared-driver covariance in independently oriented object frames.
class SelectorPlanes(unittest.TestCase):
    ## @brief Radial responses give an isotropic projected covariance after correction.
    def test_rayleigh(self):
        row = list(map(float, [
            2, 10, 0, 0, 0, 1, 0, 6, 0, 1, 0, 0, 4,
            10, 0, 0, 0, -1, 0, 6, 0, 1, 0, 0, 4]))
        planes = study.project(row, study.density(MESSAGE))
        self.assertEqual(planes["crossOff"], (0, 0, 12, 0, 8, 2))
        self.assertEqual(planes["rawDefault"], (0, 0, 8, 0, 8, 2))
        with localcontext() as context:
            context.prec = 60
            reference = 1 - Decimal("-.25").exp()
            self.assertLess(abs(study.moments.disk(*planes["rawDefault"]) - reference),
                            Decimal("1e-54"))

    ## @brief Different RTN frames swap the projected radial and normal components.
    def test_rotation(self):
        row = list(map(float, [
            1, 4, 0, 0, 0, 0, -2, 4, 1, 9, 2, 3, 16,
            0, 3, 0, 0, 0, 1, 25, 4, 36, 5, -6, 49]))
        raw = MESSAGE.replace(b"2 0 0 [m]", b"2 1 -4 [m]").replace(b"8 0 0 [m]", b"8 1 4 [m]")
        planes = study.project(row, study.density(raw))
        # Plane axes are X and Y. Projected responses are (1,-2) and (1,2).
        self.assertEqual(planes["crossOff"], (-4, 3, 53, 7, 41, 1))
        self.assertEqual(planes["rawDefault"], (-4, 3, 51, 7, 49, 1))
        # A nonsymmetric outer product must contribute both cross terms.
        raw = raw.replace(b"8 1 4 [m]", b"4 1 4 [m]")
        self.assertEqual(study.project(row, study.density(raw))["rawDefault"],
                         (-4, 3, 51, 8, 45, 1))

    ## @brief Reject incomplete pairs, bad ordering, duplicate fields and invalid units or values.
    def test_malformed_density(self):
        for original, replacement in (
                (b"OBJECT1", b"OBJECT2"), (b"OBJECT = OBJECT2", b""),
                (b"OBJECT = OBJECT1", b""), (b"[m]", b"[km]"), (b"[m/sec]", b"[km/s]"),
                (b"2 0 0", b"2 0"), (b"2 0 0", b"NaN 0 0"), (b"2 0 0", b"2 0 0 0"),
                (b".5", b"-1"), (b".5", b"1e999"), (b".5", b"1e-999"), (b".5", b"1 [m]"),
                (b".5", b".5\nCOMMENT DCP Density Forecast Uncertainty = 0"),
                (b"RTN Vel", b"Missing"), (b"RTN Pos", b"Missing")):
            with self.subTest(original=original, replacement=replacement), self.assertRaises(ValueError):
                study.density(MESSAGE.replace(original, replacement, 1))

    ## @brief Compare against an unrounded reference even across an inclusive binary64 threshold.
    def test_unrounded_cuts(self):
        cut = 1e-6
        reference = Decimal.from_float(cut)
        below = math.nextafter(cut, 0.)
        exact = study.measure(cut, reference)
        self.assertTrue(exact["within"] and exact["decisions_match"])
        flipped = study.measure(below, reference)
        self.assertTrue(flipped["within"])
        self.assertFalse(flipped["decisions_match"])
        self.assertFalse(study.measure(cut, reference - Decimal("1e-30"))["decisions_match"])
        self.assertFalse(study.measure(1e-81, Decimal("1.000000000002e-81"))["within"])

    ## @brief Exactly one part in a trillion passes while the next representable value fails.
    def test_inclusive_limit(self):
        actual = (10**12 + 1) / 2**40
        with localcontext() as context:
            context.prec = 60
            reference = Decimal(10**12) / 2**40
        self.assertTrue(study.measure(actual, reference)["within"])
        self.assertFalse(study.measure(math.nextafter(actual, 1.), reference)["within"])

    ## @brief A numerical miss or a changed cut fails the study even on an unselected plane.
    def test_summary(self):
        selected = study.measure(.25, Decimal(".25"))
        cases = [dict(sheet_row=2, crossOff=dict(plane=selected, selected=selected))]
        for actual, reference, passed, matched in (
                (.1, Decimal(".1"), 2, 8), (.2, Decimal(".21"), 1, 8),
                (math.nextafter(1e-6, 0.), Decimal.from_float(1e-6), 2, 7)):
            row = dict(sheet_row=3, crossOff=dict(plane=study.measure(actual, reference),
                                                selected=None))
            result = study.summarize(cases + [row], "crossOff")
            self.assertEqual(result["status"], "pass" if passed == 2 and matched == 8 else "fail")
            self.assertEqual((result["selected"], result["selected_within_tolerance"]), (1, 1))
            self.assertEqual((result["compared"], result["within_tolerance"]), (2, passed))
            self.assertEqual((result["thresholds_compared"], result["thresholds_matched"]),
                             (8, matched))

    ## @brief A missing verified input must return an unavailable status and a nonzero exit.
    def test_missing_inputs(self):
        with tempfile.TemporaryDirectory() as directory, contextlib.redirect_stdout(io.StringIO()):
            output = Path(directory) / "report.json"
            status = study.main(["--driver", "missing", "--handoff", directory,
                                 "--fixtures", directory, "--output", str(output)])
            self.assertEqual(status, 3)
            self.assertEqual(json.loads(output.read_bytes())["status"], "reference_unavailable")

    ## @brief Preserve selected failures and reject missing or mislabeled observations.
    def test_driver_contract(self):
        stage = dict(name="plane", attempted=True, success=True, code=10, pc=.25)
        call = dict(name="rawDefault", density=True, status="returned", stages=[stage],
                    code=10, pc=.25)
        reference = Decimal(".25")
        self.assertTrue(study.check(call, "rawDefault", reference)["selected"]["within"])
        self.assertIsNone(study.check(dict(call, code=25), "rawDefault", reference)["selected"])
        for changes in (dict(name="crossOff"), dict(status="error"), dict(density=False),
                        dict(stages=[]), dict(stages=[dict(stage, success=False)]),
                        dict(stages=[dict(stage, pc=None)]), dict(pc=None), dict(code=0),
                        dict(pc=.2), dict(stages=[dict(stage, name="reduced")])):
            with self.subTest(changes=changes), self.assertRaises(study.generate.DriverFailed):
                study.check(dict(call, **changes), "rawDefault", reference)
