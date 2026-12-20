## @file test_precision.py
# @brief Verify that the independent numerical audit separates errors by calculation stage.
# @author Watson
"""Synthetic checks for the high precision audit."""

from decimal import Decimal
import unittest
from unittest.mock import patch

if __package__:
    from . import precision
else:
    import precision


## @brief Check the attribution of relative differences and unrecoverable capture errors.
class Precision(unittest.TestCase):
    ## @brief Supply two artificial records with exactly representable probabilities.
    def setUp(self):
        ## @brief Simplified two-row identity mapping with distinct radii.
        self.cases = {2: ("a", [1.0]), 3: ("b", [2.0])}
        ## @brief Two matching in-memory estimates from the synthetic driver.
        self.records = [dict(sheet_row=i, id=name, radius_m=r[0], status="ok", disk="0.5",
                             mean_x_m="0.1", mean_y_m="0", xx_m2="1", xy_m2="0", yy_m2="1")
                        for i, (name, r) in self.cases.items()]
        ## @brief Independent historical probabilities keyed by case.
        self.reference = {"a": (2, .25), "b": (3, .5)}

    ## @brief Vary each stage independently, including a coincident end-to-end result.
    def test_error_attribution(self):
        with patch.object(precision.projection, "project", return_value=(Decimal(1),)), \
             patch.object(precision.moments, "disk", side_effect=[
                 Decimal(".25"), Decimal(".125"), Decimal(".5"), Decimal(".5")]) as disk:
            result = precision.audit(self.cases, self.records, self.reference)
        self.assertEqual(result["incompatible_rows"], [])
        self.assertEqual(result["math_status"], "fail")
        a, b = result["rows"]
        self.assertEqual(disk.call_args_list[1].args[0], Decimal.from_float(.1))
        self.assertEqual(a["relative"]["integration"], "3")
        self.assertEqual(a["relative"]["projection"], "0.5")
        self.assertEqual(a["relative"]["native_to_full"], "1")
        self.assertEqual(a["relative"]["full_to_workbook"], "0")
        self.assertTrue(all(Decimal(x) == 0 for x in b["relative"].values()))
        self.assertEqual(result["summary"]["integration"]["worst_sheet_row"], 2)
        self.assertEqual(result["summary"]["integration"]["within_tolerance"], 1)
        self.assertEqual(result["summary"]["full_to_workbook"]["within_tolerance"], 2)

    ## @brief Two closed error intervals may touch but cannot pass when separated.
    def test_distinct_targets(self):
        low, high = Decimal(".4999999999995"), Decimal(".5000000000005")
        self.assertFalse(precision.disjoint(low, high))
        self.assertTrue(precision.disjoint(high.next_plus(), low))
        self.assertTrue(precision.disjoint(Decimal("1e-168"), Decimal("1.000000001e-168")))
        with patch.object(precision.projection, "project", return_value=(Decimal(1),)), \
             patch.object(precision.moments, "disk", return_value=Decimal(".5")):
            result = precision.audit(self.cases, self.records, self.reference)
        self.assertEqual(result["incompatible_rows"], [2])
        self.assertEqual(result["math_status"], "pass")
        self.assertEqual(result["summary"]["native_to_workbook"]["within_tolerance"], 1)

    ## @brief Reject a classification change even within the relative tolerance.
    def test_threshold_flip(self):
        import math
        for record in self.records:
            record["disk"] = "1.e-7"
        nearby = Decimal.from_float(math.nextafter(1.e-7, 0.))
        with patch.object(precision.projection, "project", return_value=(Decimal(1),)), \
             patch.object(precision.moments, "disk", return_value=nearby):
            result = precision.audit(self.cases, self.records, self.reference)
        self.assertEqual(result["summary"]["native_to_full"]["within_tolerance"], 2)
        self.assertEqual(result["math_flip_rows"], [2, 3])
        self.assertEqual(result["math_status"], "fail")

    ## @brief Reject missing or duplicate rows before attributing errors to the wrong case.
    def test_bad_batch(self):
        for rows in (self.records[:1], self.records[::-1], [self.records[0]] * 2):
            with self.assertRaises(ValueError):
                precision.audit(self.cases, rows, self.reference)
        self.reference["a"] = (3, .5)
        with self.assertRaises(ValueError):
            precision.audit(self.cases, self.records, self.reference)

    ## @brief No placeholder zero may substitute for a failed native or high precision method.
    def test_failed_method(self):
        self.records[0]["status"] = "pc.no_convergence"
        with self.assertRaises(precision.generate.DriverFailed):
            precision.audit(self.cases, self.records, self.reference)
        self.records[0]["status"] = "ok"
        with patch.object(precision.projection, "project", return_value=(Decimal(1),)), \
             patch.object(precision.moments, "disk", return_value=Decimal(0)):
            with self.assertRaises(ArithmeticError):
                precision.audit(self.cases, self.records, self.reference)

    ## @brief Score relative error with inclusive decimal tolerance for arbitrarily small masses.
    def test_near_cut(self):
        self.assertEqual(precision.relative(Decimal("1.000000000001e-168"),
                                            Decimal("1e-168")), Decimal("1e-12"))
        for bad in ["0", "-1", "Infinity", "NaN", "1.1"]:
            with self.assertRaises(ArithmeticError):
                precision.relative(Decimal(".1"), Decimal(bad))
            with self.assertRaises(ArithmeticError):
                precision.relative(Decimal(bad), Decimal(".1"))


if __name__ == "__main__":
    unittest.main()
