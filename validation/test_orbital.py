## @file test_orbital.py
# @brief Reject incomplete and misleading orbital comparisons.
# @author Watson
"""Check routing, precision and statistical evidence separately."""
import unittest

if __package__:
    from . import orbital, plane_reference
else:
    import orbital
    import plane_reference


## @brief Exercise the method-specific reference comparator on synthetic records.
class Orbital(unittest.TestCase):
    ## @brief Fix all sample sizes from external estimates before any draws.
    def test_precision_budget(self):
        records = {i: dict(sample=[p]) for i, p in enumerate((.02, .001, 1.e-7), 2)}
        sizes, deferred = orbital.precision_design(records, 2000000)
        self.assertEqual(sizes, {2: 100000, 3: 2000000})
        self.assertEqual(deferred, {4: 20000000000})
        entire, remaining = orbital.precision_design(records, 20000000000)
        self.assertEqual(entire, {**sizes, **deferred})
        self.assertFalse(remaining)
        for cap in (0, 99999, 2**35):
            with self.assertRaises(ValueError):
                orbital.precision_design(records, cap)
        for invalid in (0., -1., 1.01, float("nan")):
            with self.assertRaises(ValueError):
                orbital.precision_design({2: dict(sample=[invalid])}, 100000)

    ## @brief Reject malformed, nonfinite and incomplete records.
    def test_parse(self):
        for text in ("", "bad input", "id 10 0 nan", "id 10\nid 20", "different 10"):
            with self.assertRaises(ValueError):
                orbital.parse(text, "id", 0)

    ## @brief Ensure method families are distinct even at numerically equal values.
    def test_method(self):
        self.assertEqual(orbital.family(25), 2)
        self.assertEqual(orbital.family(35), 3)
        self.assertEqual(orbital.family(36), 2)
        for code in (11, 15, 99):
            with self.assertRaises(ValueError):
                orbital.family(code)

    ## @brief Keep underflow and unsupported saturation distinct on the external plane path.
    def test_plane_failure(self):
        for error in (6, 7, 8):
            record = dict(kernel="principal")
            line = f"1 principal error.{error}"
            if error == 8:
                with self.assertRaises(ValueError):
                    plane_reference.parse([record], [line])
            else:
                plane_reference.parse([record], [line])
                self.assertFalse(record["passed"])
                self.assertEqual(record["failure"], f"error.{error}")

    ## @brief Test inclusive relative errors without a near-zero absolute floor.
    def test_accuracy(self):
        self.assertTrue(orbital.close(1.0001e-18, 1e-18, .001))
        self.assertFalse(orbital.close(1.0001e-18, 1e-18, 1e-12))
        self.assertFalse(orbital.close(None, 1e-18, 1e-12))
        self.assertFalse(orbital.close(0, 1e-18, .001))

    ## @brief Count plane agreement at the integration tolerance beside the strict scores.
    def test_agreement(self):
        near, far = 1e-5 * (1 + 1e-8), 1e-5 * (1 + 1e-5)
        rows = [
            dict(reference=dict(flags=[0, 0, 0], stages=[1e-5, 1e-5, 1e-5]),
                 actual=dict(adopted=near, stages=[near, None, None]),
                 passed=dict(route=True, selected=False)),
            dict(reference=dict(flags=[0, 0, 0], stages=[1e-5, 1e-5, 1e-5]),
                 actual=dict(adopted=far, stages=[far, None, None]),
                 passed=dict(route=True, selected=False)),
            dict(reference=dict(flags=[1, 0, 0], stages=[1e-5, 2e-5, 2e-5]),
                 actual=dict(adopted=2e-5, stages=[near, 2e-5, None]),
                 passed=dict(route=True, selected=True)),
            dict(reference=dict(flags=[1, 0, 0], stages=[1e-5, 2e-5, 2e-5]),
                 actual=dict(adopted=3e-5, stages=[None, 3e-5, None]),
                 passed=dict(route=True, selected=False)),
            dict(reference=dict(flags=[0, 0, 0], stages=[1e-5, 1e-5, 1e-5]),
                 actual=dict(adopted=1e-5, stages=[1e-5, None, None]),
                 passed=dict(route=False, selected=False)),
        ]
        result = orbital.agreement(rows)
        largest = result.pop("largest_plane_selection_difference")
        self.assertAlmostEqual(largest, 1e-5, delta=1e-12)
        self.assertEqual(result, dict(relative_tolerance=1e-6, absolute_tolerance=1e-300,
                                      plane=3, selected=2, plane_selections=3))

    ## @brief Inclusive decision checks distinguish an adopted result from a forced one.
    def test_decisions(self):
        import math
        for cut in (1.e-8, 1.e-7, 1.e-6, 1.e-4):
            lo = math.nextafter(cut, 0.)
            hi = math.nextafter(cut, 1.)
            ref = dict(flags=[1, 1, 0], stages=[cut, lo, cut])
            actual = dict(method=35, attempted=[True, True, True, False],
                          adopted=hi, stages=[cut, cut, hi])
            result = orbital.decisions(actual, ref)
            self.assertEqual(result["flips"]["reduced"], [cut])
            self.assertEqual(result["flips"]["selected"], [])
            self.assertIsNone(result["exact_method"])
            self.assertIsNone(result["attempts"])
            ref.update(method=30, attempted=[True, True, True, False])
            result = orbital.decisions(actual, ref)
            self.assertFalse(result["exact_method"])
            self.assertTrue(result["attempts"])

    ## @brief Check interior endpoints against direct probability sums starting at zero hits.
    def test_binomial_brackets(self):
        from decimal import Decimal, localcontext
        import math
        import os
        from pathlib import Path
        import subprocess
        if "CONJKIT_CANDIDATE" not in os.environ:
            self.skipTest("set CONJKIT_CANDIDATE to test the validation executables")
        driver = Path(os.environ["CONJKIT_CANDIDATE"]).with_name("conjkit_orbital").resolve()

        ## @brief Direct lower-tail sum using a zero-success starting probability.
        # @param n Independent trials.
        # @param k Last included count.
        # @param p Trial probability as a binary64 number.
        # @return Probability of at most k successes.
        def cdf(n, k, p):
            x = Decimal.from_float(p)
            odds = x/(1-x)
            total = mass = (1-x)**n
            for j in range(1, k+1):
                mass *= odds*(n-j+1)/j
                total += mass
            return total

        with localcontext() as ctx:
            ctx.prec = 85
            target = 1 - Decimal.from_float((1 + .9999)/2)
            for trials, hits in ((436162, 1998), (3272653, 2008), (13196630, 2022),
                                 (4136504654, 1982), (11644832606, 2148)):
                with self.subTest(n=trials, h=hits):
                    raw = subprocess.check_output([str(driver), "--limits", str(hits), str(trials)])
                    lo, hi = map(float, raw.split())
                    self.assertLessEqual(1-cdf(trials, hits-1, lo), target)
                    self.assertGreater(1-cdf(trials, hits-1, math.nextafter(lo, 1.)), target)
                    self.assertLessEqual(cdf(trials, hits, hi), target)
                    self.assertGreater(cdf(trials, hits, math.nextafter(hi, 0.)), target)

    ## @brief Run the installed algorithms on a synthetic message in a complete orbital study.
    def test_native(self):
        import os
        from pathlib import Path
        import subprocess
        if "CONJKIT_CANDIDATE" not in os.environ:
            self.skipTest("set CONJKIT_CANDIDATE to test the validation executables")
        driver = Path(os.environ["CONJKIT_CANDIDATE"]).with_name("conjkit_orbital")
        raw = (Path(__file__).resolve().parents[1]/"examples/synthetic.cdm").read_bytes()
        message = raw.replace(b"TCA =", b"COMMENT HBR = 60 [m]\nTCA =", 1)
        command = [str(driver.resolve()), "8192", "271828"]
        output = subprocess.run(command, input=message, capture_output=True, check=True)
        result = orbital.parse(output.stdout.decode(), "SYNTHETIC-001", 8192)
        self.assertEqual(result["method"], 10)
        self.assertTrue(result["review"])  # Both synthetic position–velocity blocks are zero.
        self.assertEqual(result["attempted"], [True, False, False, False])
        self.assertEqual(result["flags"], [0, 0, 0])
        self.assertEqual(result["stages"][0], result["adopted"])
        for profile, modes in (("plane", ["rawPlane", "adjustedPlane"]),
                               ("full", ["rawDefault", "crossOff", "forcedThree"])):
            trace = subprocess.check_output([str(driver.resolve()), "--trace", profile],
                                            input=message.replace(b"GCRF", b"EME2000")).decode().splitlines()
            self.assertEqual([line.split()[1] for line in trace if line.startswith("call ")], modes)
            self.assertEqual(sum(line.startswith("stage ") for line in trace),
                             2 if profile == "plane" else 9)
        self.assertTrue(orbital.close(result["adopted"], .0030907961014456204, 1e-12))
        # At 1 m/s dispersion, the overlap model changes across the sphere.
        # Compare the count to a separately refined mesh, retaining the disagreement
        # with the frozen plane even though both calculations converge.
        self.assertTrue(orbital.close(result["raw_nc"][1], .0030615426620, 1e-6))
        self.assertFalse(orbital.close(result["raw_nc"][1], result["adopted"], .001))
        # In the low-velocity-dispersion limit both counts approach the disk mass.
        quiet = message.replace(b"= 1 [m**2/s**2]", b"= 0.0001 [m**2/s**2]")
        low = subprocess.run(command, input=quiet, capture_output=True, check=True)
        quiet_result = orbital.parse(low.stdout.decode(), "SYNTHETIC-001", 8192)
        self.assertEqual(quiet_result["adopted"], result["adopted"])
        for count in quiet_result["raw_nc"]:
            self.assertTrue(orbital.close(count, result["adopted"], 1e-6))
        lo, hi = result["central"]
        self.assertLess(lo, result["adopted"])
        self.assertGreater(hi, result["adopted"])
        limits = [str(driver.resolve()), "--limits"]
        bounds = subprocess.check_output(limits+list(map(str, result["counts"])))
        self.assertEqual(list(map(float, bounds.split())), result["central"])
        self.assertNotEqual(subprocess.run(limits+["3", "2"], capture_output=True).returncode, 0)
        self.assertNotEqual(subprocess.run(command, input=raw, capture_output=True).returncode, 0)

    ## @brief Verify the predeclared two-sided comparison, including zero-hit and extreme cases.
    def test_proportions(self):
        self.assertEqual(orbital.proportions([0, 10], [0, 10]), 1.)
        self.assertLess(orbital.proportions([0, 100], [50, 100]), .001)
        self.assertGreater(orbital.proportions([100, 10000], [108, 10000]), .001)
        for bad in ([0, 0], [-1, 10], [11, 10], [.5, 3]):
            with self.assertRaises(ValueError):
                orbital.proportions(bad, [0, 10])
