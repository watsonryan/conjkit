## @file test_error_budget.py
# @brief Check trace identity, common axes, tiny probabilities and signed stage changes.
# @author Watson
from decimal import Decimal
import math
from pathlib import Path
import struct
from tempfile import TemporaryDirectory
import unittest

if __package__:
    from . import error_budget as budget, compare
else:
    import error_budget as budget
    import compare


## @brief Regression tests with independently constructed trace fields and exact decimal differences.
class ErrorBudget(unittest.TestCase):
    ## @brief Distinguish decimal changes below one binary64 step and preserve negative increments.
    def test_step(self):
        item = budget.step("0.0000001", "0.0000000999999999999999999999")
        self.assertEqual(Decimal(item["signed"]), Decimal("-1e-28"))
        self.assertEqual(Decimal(item["relative"]), Decimal("1e-21"))
        self.assertEqual(item["binary64"]["ulp_distance"], 0)
        self.assertIsNone(budget.step("0", "1e-100")["relative"])
        self.assertIsNone(budget.step("0", "1e-500")["binary64"])
        self.assertEqual(budget.step("1", str(math.nextafter(1., 0.)))["binary64"]["ulp_distance"], 1)
        with self.assertRaises(ValueError):
            budget.step("NaN", "1")

    ## @brief Carry signed geometry into a common frame before computing absolute or ULP distances.
    def test_alignment(self):
        geometry = dict(x=-4., y=1., xx=32., xy=-3., yy=2.)
        ablation = dict(common_mean_difference_m=["-0.5", "0.25"],
                        common_covariance_difference_m2=["2", "1", "-0.5"])
        result = budget.aligned(geometry, ablation)
        self.assertEqual([result[k]["reference"] for k in geometry], [-4.5, 1.25, 34., -2., 1.5])
        self.assertEqual(result["xy"]["relative_error"], .5)
        self.assertEqual(result["x"]["ulp_distance"], 2**49)

    ## @brief Missing diagnostics never imply equality, and time windows are compared in seconds.
    def test_windows(self):
        stage = dict(name="integrated", search=dict(begin_s=-2., end_s=9., samples=10.))
        entries = {("forcedThree", "out.Nc3DInfo.Tmin", "1", "1"):
                   ("double", struct.pack(">d", -1.).hex())}
        result = budget.diagnostics(stage, "forcedThree", entries)
        self.assertEqual(result["begin_s"]["relative_error"], 1.)
        self.assertIsNone(result["end_s"]["identical"])
        self.assertIsNone(result["samples"]["reference"])

    ## @brief Reject shorter inventories, duplicate worksheet keys and altered row identities.
    def test_identity(self):
        cases = {2: ("A", []), 3: ("B", [])}
        hashes = {"A.cdm": "a", "B.cdm": "b"}
        rows = [dict(sheet_row=2, id="A", cdm_sha256="a"), dict(sheet_row=3, id="B", cdm_sha256="b")]
        self.assertEqual(budget.index(rows[::-1], cases, hashes)[3], rows[1])
        for bad in (rows[:1], rows+[rows[0]], rows[:1]+[dict(rows[1], cdm_sha256="a")],
                    rows[:1]+[dict(rows[1], id="A")]):
            with self.assertRaises(ValueError):
                budget.index(bad, cases, hashes)

    ## @brief Hash the exact saved bytes and reject duplicate JSON keys even under a valid digest.
    def test_binding(self):
        with TemporaryDirectory() as d:
            path = Path(d)/"capture.json"
            path.write_bytes(b'{"cases": 53}')
            pin = compare.digest(path.read_bytes())
            self.assertEqual(budget.read(path, pin), {"cases": 53})
            path.write_bytes(b'{"cases": 53, "cases": 1}')
            with self.assertRaisesRegex(ValueError, "digest"):
                budget.read(path, pin)
            with self.assertRaisesRegex(ValueError, "duplicate"):
                budget.read(path, compare.digest(path.read_bytes()))
