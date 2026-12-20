## @file test_hall_windows.py
# @brief Check independent correlated crossing windows, covariance roles and branch exclusion.
# @author Watson
import math
import unittest
from unittest.mock import patch

if __package__:
    from . import hall_windows as windows
else:
    import hall_windows as windows

## @brief Optional numerical dependency.
np = windows.np


## @brief Refuse malformed or disjoint physical domains.
class WindowIdentity(unittest.TestCase):
    ## @brief Exercise a clipped window, endpoint contact, reversed bounds and missing support.
    def test_overlap(self):
        self.assertEqual(windows.overlap((-5., 3.), (-1., 7.)), (-1., 3.))
        for candidate in ((3., 4.), (1., -2.), (0., math.nan), (-math.inf, 0.)):
            with self.assertRaises(ValueError):
                windows.overlap((-5., 3.), candidate)

    ## @brief Pin both Cartesian states in SI and catch one-unit, frame, role and clock changes.
    def test_source(self):
        decoded = {"HBR": 2., "sigp": .1, "sigs": .1}
        raw = "TCA = 2021-01-01T00:00:00.123\nCOMMENT HBR = 2 [m]\n"
        for i, role in enumerate("ps", start=1):
            raw += f"OBJECT = OBJECT{i}\nOBJECT_DESIGNATOR = {i}\nREF_FRAME = EME2000\n"
            for j, axis in enumerate("XYZ", start=1):
                raw += f"{axis} = {i} [km]\n{axis}_DOT = {j} [km/s]\n"
                decoded[f"r{i}.{j}"] = 1000.*i
                decoded[f"v{i}.{j}"] = 1000.*j
            for j in range(1, 37):
                decoded[f"C{i}.{j}"] = 1.
            for j in range(1, 7):
                decoded[f"Gvec{role}.{j}"] = .25
        key = "1_conj_2_example"
        native = dict(tai_ns=1609459237123000000, decoded=decoded, id=key)
        row = dict(id=key, native=native, reference=dict(decoded=decoded.copy()))
        self.assertEqual(windows.identity(raw.encode(), row)["objects"], ["1", "2"])
        for token, replacement in (("EME2000", "GCRF"), ("[km]", "[m]"), ("[km/s]", "[m/s]"),
                                   ("00.123", "00.122"), ("DESIGNATOR = 2", "DESIGNATOR = 3")):
            with self.assertRaises(ValueError):
                windows.identity(raw.replace(token, replacement).encode(), row)
        native["decoded"]["C1.7"] += 1.e-6
        with self.assertRaises(ValueError):
            windows.identity(raw.encode(), row)


## @brief Exercise joint-vs-marginal derivatives, stationary roots and a missing branch.
@unittest.skipIf(np is None, "optional branch check requires NumPy")
class CorrelatedBranches(unittest.TestCase):
    ## @brief A longitude wrap is valid, while dropping correlation or confusing SI units fails.
    def test_covariance(self):
        mean = np.arange(12, dtype=float)
        saved = mean.copy()
        saved[5] += 2*math.pi
        saved[11] -= 2*math.pi
        locator = np.eye(12)
        joint = locator.copy()
        joint[0, 6] = joint[6, 0] = .75
        factor = np.linalg.cholesky(joint)
        errors = windows.consistency(mean, factor, saved, locator, joint)
        self.assertLess(max(errors.values()), 1.e-14)
        for location, final in ((joint, joint), (locator, locator), (locator, joint*1.e6)):
            with self.assertRaises(ValueError):
                windows.consistency(mean, factor, saved, location, final)

    ## @brief Both coincidence solvers must propagate the same final joint uncertainty.
    def test_propagation(self):
        locator = np.eye(12)
        joint = locator.copy()
        joint[0, 6] = joint[6, 0] = .75
        moments = dict(epoch_mean=np.zeros(12), octave_locator_covariance=locator,
                       reconstructed_joint_covariance=joint)
        derivative = np.column_stack((-np.eye(6), np.eye(6)))
        with patch.object(windows.geometry, "linearize", return_value=(None, derivative)) as solve:
            result = windows.final_covariance(moments, 0.)
        for key in ("marginal_locator", "joint_locator"):
            self.assertEqual(result[key][0][0], .5)
        factors = [call.args[1] for call in solve.call_args_list]
        for factor, expected in zip(factors, (locator, joint)):
            np.testing.assert_allclose(factor @ factor.T, expected, rtol=1.e-14, atol=0.)

    ## @brief Two circular paths meet at the initial epoch. The fitted norm and slope vanish.
    def test_fixed(self):
        orbit = math.sqrt(windows.nonlinear.MU/6950.**3)
        mean = np.array([orbit, 0., 0., 0., 0., 0., orbit, 0., 0., 0., 1., 0.])
        tangent = np.diag([1.e-9, 1.e-5, 1.e-5, 1.e-5, 1.e-5, 1.e-4]*2)
        slope, errors, _, velocity = windows.fixed(mean, tangent, 0.)
        self.assertEqual(slope, 0.)
        self.assertEqual(float(errors @ errors), 0.)
        self.assertAlmostEqual(np.linalg.norm(velocity), math.sqrt(2.)*orbit*6950., places=12)
        for epoch in (-.01, .01):
            derivative = windows.fixed(mean, tangent, epoch)[0]
            self.assertGreater(epoch*derivative, 0.)

    ## @brief Never move the winning branch from a different revolution into this encounter.
    def test_adjacent(self):
        roots = [(-10., 2.), (0., 30.), (8., 150.)]

        ## @brief Supply analytic local minima with a lower cost outside the reported windows.
        def solve(mean, factor, seed):
            return dict(cost=dict(roots)[seed], seconds=seed), None, None

        seeds = [(value, epoch) for epoch, value in roots]
        with patch.object(windows, "survey", return_value=seeds), \
             patch.object(windows, "coincidence", side_effect=solve):
            grid, selected = windows.search([.5], None, (-4., 9.), (-3., 6.), 100, .5)
            self.assertEqual(selected[0]["seconds"], 0.)
            self.assertFalse(grid["roots"][0]["native"])
            self.assertFalse(grid["roots"][2]["captured"])
            roots[2] = (8., 45.)
            with self.assertRaises(ValueError):
                windows.search([.5], None, (-4., 9.), (-3., 6.), 100, .5)
            with self.assertRaises(ValueError):
                windows.search([.5], None, (-11., 9.), (-3., 6.), 100, .5)

    ## @brief Multiple stationary branches in one neighborhood must remain ambiguous.
    def test_ambiguous(self):
        with patch.object(windows, "fixed", side_effect=lambda m, f, t: (t*(t*t-1.),)):
            with self.assertRaises(ValueError):
                windows.coincidence([.1], None, 0.)

    ## @brief Stop as soon as any quadrature or solver evaluation exits common time support.
    def test_support(self):
        control = (np.zeros((1, 10)), np.ones(1))

        ## @brief One intentionally out-of-window derivative evaluation.
        def outside(orbit, fixed, *args):
            return orbit(fixed, np.array([1.0001+1.e-16j]))

        with patch.object(windows.nonlinear, "sparse", return_value=control), \
             patch.object(windows.nonlinear, "crossings", side_effect=outside):
            with self.assertRaisesRegex(ValueError, "leaves common time support"):
                windows.integrate(np.zeros(12), np.eye(12), np.zeros(12), 0., .002, (-1., 1.), 0.)


if __name__ == "__main__":
    unittest.main()
