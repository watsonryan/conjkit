## @file test_physical_cuts.py
# @brief Sweep centered isotropic encounters across exact decimal and binary64 probability cuts.
# @author Watson
"""Run with conjkit_candidate as the sole argument for a JSON comparison of all radii."""

import argparse
from decimal import Decimal as D, Inexact, localcontext
import json
import math
import os
from pathlib import Path
import subprocess
import unittest


## @brief Decimal comparison points independent of any provider's particular policy.
CUTS = ("1e-8", "1e-7", "1e-6", "1e-4")
## @brief Relative acceptance tolerance from the plane regression tests, never a policy margin.
RTOL = D("1e-12")
## @brief Binary64 radius offsets on each side of the rounded log1p inversion.
STEPS = 8


## @brief Generate distinct consecutive radii around a nominal unit-sigma inverse CDF.
# @param cut Exact decimal threshold.
# @return Increasing list of radii in meters including the nominal rounded inversion.
def radii(cut):
    center = math.sqrt(-2 * math.log1p(-float(cut)))
    values = [center]
    for _ in range(STEPS):
        values.insert(0, math.nextafter(values[0], 0.0))
        values.append(math.nextafter(values[-1], math.inf))
    return values


## @brief Bound the exact mass for a representable radius with Decimal exp and its neighbors.
# @param radius Binary64 radius in meters. The projected standard deviation is one meter.
# @return Lower bound, central high precision value and upper bound for the mathematical Pc.
def mass(radius):
    with localcontext() as ctx:
        ctx.prec = 180
        # These dyadic inputs have finite decimal expansions. Refuse inexact squaring.
        ctx.traps[Inexact] = True
        exponent = -D.from_float(radius) ** 2 / 2
        ctx.traps[Inexact] = False
        # Decimal.exp is correctly rounded. Subtraction is exact at this precision.
        tail = exponent.exp()
        ctx.traps[Inexact] = True
        return 1 - tail.next_plus(), 1 - tail, 1 - tail.next_minus()


## @brief Decode successful native rows and verify every field of the centered analytic path.
# @param output Text returned by the native candidate binary in input order.
# @param count Required number of rows for the current sweep.
# @return Ordered native probabilities.
def decode(output, count):
    lines = output.splitlines()
    if len(lines) != count:
        raise ValueError("wrong number of physical comparison rows")
    result = []
    for index, line in enumerate(lines, 2):
        fields = line.split()
        if len(fields) != 16 or fields[:3] != [str(index), "native", "ok"]:
            raise ValueError(f"bad native response for row {index}: {line}")
        # Offset, speed, miss, projected mean, covariance, sigmas, evaluations and delta.
        if tuple(map(float, fields[3:-1])) != (0, 15000, 0, 0, 0, 1, 0, 1, 1, 1, 0, 0):
            raise ValueError(f"changed plane or integration path for row {index}: {line}")
        probability = float(fields[-1])
        if not 0 < probability < 1:
            raise ValueError(f"invalid probability for row {index}: {line}")
        result.append(probability)
    return result


## @brief Run native rectilinear encounter preparation and the disk estimator for each radius.
# @param driver Path to the validation-only conjkit_candidate executable.
# @param values Ordered binary64 radii in meters.
# @return Ordered native probabilities after geometry and protocol verification.
def native(driver, values):
    # Common position, opposite transverse velocities, independent isotropic 0.5 m² per axis.
    primary = "7000000 0 0 0 7500 0 .5 0 .5 0 0 .5"
    secondary = "7000000 0 0 0 -7500 0 .5 0 .5 0 0 .5"
    data = "".join(f"{i} {r!r} {primary} {secondary}\n" for i, r in enumerate(values, 2))
    process = subprocess.run([str(driver.resolve()), "native"], input=data, text=True,
                             capture_output=True, check=True, timeout=30)
    return decode(process.stdout, len(values))


## @brief Compare one radius without granting decision authority to a numerical tolerance.
# @param token Decimal threshold as a source string.
# @param offset Count of representable radius steps from the log1p inversion.
# @param radius Actual binary64 input to the native driver.
# @param value Native probability estimate.
# @return JSON-ready comparison with distinct exact and rounded oracle comparisons.
def compare(token, offset, radius, value):
    cut = D(token)
    binary_cut = D.from_float(float(cut))
    lower, exact, upper = mass(radius)
    if any(lower < threshold <= upper for threshold in (cut, binary_cut)):
        raise ArithmeticError("insufficient precision for the oracle threshold comparison")
    if float(lower) != float(upper):
        raise ArithmeticError("insufficient precision for the rounded oracle")
    estimate = D.from_float(value)
    absolute = abs(estimate - exact)
    relative = absolute / exact
    decimal_agrees = (estimate >= cut) == (lower >= cut)
    binary_agrees = (estimate >= binary_cut) == (lower >= binary_cut)
    return {
        "method": "encounter.prepare.independent+pc.disk.centered_isotropic",
        "cut": token, "binary_cut_hex": float(cut).hex(), "offset": offset,
        "radius_m": radius, "radius_hex": radius.hex(), "sigma_m": 1,
        "pc": value, "pc_hex": value.hex(), "reference": str(exact),
        "reference_lower": str(lower), "reference_upper": str(upper),
        "reference_rounded_hex": float(exact).hex(), "bit_identical": value == float(exact),
        "absolute_error": str(absolute), "relative_error": str(relative),
        "relative_tolerance": str(RTOL), "within_tolerance": relative <= RTOL,
        "reference_ge_decimal": lower >= cut, "native_ge_decimal": estimate >= cut,
        "reference_ge_binary": lower >= binary_cut, "native_ge_binary": estimate >= binary_cut,
        "rounded_reference_ge_binary": float(exact) >= float(cut),
        "passed": relative <= RTOL and decimal_agrees and binary_agrees,
    }


## @brief Check both sides of every threshold and record the complete set of comparisons.
# @param driver Compiled native candidate.
# @return Ordered JSON-ready evidence for every requested comparison.
def sweep(driver):
    rows = []
    with localcontext() as ctx:
        ctx.prec = 100
        for token in CUTS:
            values = radii(D(token))
            predictions = native(driver, values)
            for i, radius in enumerate(values):
                rows.append(compare(token, i - STEPS, radius, predictions[i]))
    return rows


## @brief Reject malformed rows and check the oracle and compiled physical sweeps.
class PhysicalCuts(unittest.TestCase):
    ## @brief Verify the inverse CDF independently and show that each sweep crosses the cut.
    def test_oracle(self):
        with localcontext() as ctx:
            ctx.prec = 100
            for token in CUTS:
                cut = D(token)
                root = (-2 * (1 - cut).ln()).sqrt()
                values = radii(cut)
                self.assertEqual(len(set(values)), 2 * STEPS + 1)
                self.assertLess(D.from_float(values[0]), root)
                self.assertGreater(D.from_float(values[-1]), root)
                self.assertLess(mass(values[0])[2], cut)
                self.assertGreater(mass(values[-1])[0], cut)
                for radius in values:
                    low, _, high = mass(radius)
                    if D.from_float(radius) < root:
                        self.assertLess(high, cut)
                    else:
                        self.assertGreater(low, cut)

    ## @brief Reject duplicated, missing, unsuccessful, nonfinite and wrong-geometry responses.
    def test_protocol(self):
        line = "2 native ok 0 15000 0 0 0 1 0 1 1 1 0 0 1e-7\n"
        self.assertEqual(decode(line, 1), [1e-7])
        for data, count in (("", 1), (line + line, 2), (line.replace("ok", "error"), 1),
                            (line.replace("15000", "7500"), 1), (line.replace("1e-7", "nan"), 1)):
            with self.assertRaises(ValueError):
                decode(data, count)

    ## @brief Ensure an unsafe threshold crossing fails even inside the numerical tolerance.
    def test_negative_control(self):
        for token in CUTS:
            value = math.nextafter(float(token), 0.0)
            result = compare(token, STEPS, radii(D(token))[-1], value)
            self.assertTrue(result["within_tolerance"])
            self.assertFalse(result["passed"])

    ## @brief Require agreement with the physical threshold side for every native record.
    def test_native(self):
        if "CONJKIT_CANDIDATE" not in os.environ:
            self.skipTest("set CONJKIT_CANDIDATE to test the compiled physical sweeps")
        rows = sweep(Path(os.environ["CONJKIT_CANDIDATE"]))
        self.assertEqual(len(rows), len(CUTS) * (2 * STEPS + 1))
        self.assertEqual([r for r in rows if not r["passed"]], [])


## @brief Write the complete native comparison to standard output.
# @return Nonzero if any numerical or threshold check failed.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    results = sweep(parser.parse_args().driver)
    print(json.dumps(results, indent=2, allow_nan=False))
    return int(any(not record["passed"] for record in results))


if __name__ == "__main__":
    raise SystemExit(main())
