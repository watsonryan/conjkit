## @file test_hall_nonlinear.py
# @brief Check direct Gaussian crossing quadrature against analytic and one-dimensional controls.
# @author Watson
import math
import unittest

if __package__:
    from . import hall_nonlinear as nonlinear
else:
    import hall_nonlinear as nonlinear

## @brief Optional NumPy module used by the direct crossing check.
np = nonlinear.np


## @brief Verify the independent orbit, integration measure and local crossing transformation.
@unittest.skipIf(np is None, "optional nonlinear check requires NumPy")
class NonlinearCrossings(unittest.TestCase):
    ## @brief Transform a circular inclined state and recover the position and time derivative.
    def test_circular_orbit(self):
        radius = 6950.
        speed = math.sqrt(398600.4418 / radius)
        state = np.array([radius, 0., 0., 0., -.6*speed, .8*speed])
        elements = nonlinear.elements(state)
        times = np.array([0., .5*math.pi*radius/speed])
        pos = nonlinear.position(np.tile(elements, (2, 1)), times + 1e-16j)
        np.testing.assert_allclose(pos.real, [state[:3], [0., -.6*radius, .8*radius]], atol=1e-10)
        np.testing.assert_allclose(pos.imag / 1e-16, [state[3:], [-speed, 0., 0.]], atol=1e-12)

    ## @brief A first-order Cartesian perturbation must survive the round trip through elements.
    def test_epoch_derivative(self):
        state = np.array([6950., 12., -25., .07, -4.5, 6.1])
        delta = np.array([-.4, 4., .3, .01, -.002, .0001])
        elements = nonlinear.elements(state+1e-16j*delta)
        pos = nonlinear.position(elements[None, :], 0.)
        np.testing.assert_allclose(pos.imag[0] / 1e-16, delta[:3], rtol=1e-11, atol=1e-11)

    ## @brief Check ten-dimensional normalization, symmetry and mixed moments through degree six.
    def test_normal_rule(self):
        nodes, weights = nonlinear.sparse(3)
        self.assertEqual(nodes.shape, (1981, 10))
        self.assertAlmostEqual(math.fsum(weights), 1., places=11)
        np.testing.assert_allclose(weights @ nodes, np.zeros(10), atol=1e-12)
        np.testing.assert_allclose(weights @ (nodes**6), np.full(10, 15.), atol=1e-10)
        self.assertAlmostEqual(weights @ (nodes[:, 6]**4 * nodes[:, 0]**2), 3., places=11)
        self.assertAlmostEqual(weights @ np.prod(nodes[:, :3]**2, axis=1), 1., places=11)

    ## @brief Rectilinear crossing of a sphere by an isotropic Gaussian has a Rayleigh disk mass.
    def test_disk(self):
        ## @brief Map two independent cross-track offsets and elapsed time to a position.
        def straight(states, seconds):
            return np.column_stack((states[:, 0], states[:, 1], 12. * seconds))

        for direction_sign in (1., -1.):
            counts = nonlinear.crossings(straight, np.zeros((2, 3)), np.eye(3)[:, :2]*direction_sign,
                                         np.zeros(2), 0., .65, 8)
            np.testing.assert_allclose(counts, -math.expm1(-.65**2 / 2), rtol=1e-12, atol=0.)

    ## @brief A varying velocity shifts the inward hemisphere. Compare to direct disk slices.
    def test_moving_horizon(self):
        shear, radius = .12, .6

        ## @brief A Gaussian transverse displacement changes both the offset and velocity.
        def moving(states, seconds):
            return np.column_stack((states[:, 0]*(1 + shear*seconds), states[:, 1], seconds))

        # Minimum squared separation = x²/(1 + shear² x²) + y². Substitute y = R sin(theta).
        nodes, weights = np.polynomial.legendre.leggauss(48)
        angle = math.pi/2 * nodes
        y, transverse = radius*np.sin(angle), radius*np.cos(angle)
        limit = transverse / np.sqrt(1 - (shear*transverse)**2)
        expected = (math.pi/2 / math.sqrt(2*math.pi) * weights @
                    (transverse*np.exp(-.5*y*y)*[math.erf(x/math.sqrt(2)) for x in limit]))
        result = nonlinear.crossings(moving, np.zeros((1, 3)), np.eye(3)[:, :2],
                                     np.zeros(2), 0., radius, 10)
        self.assertAlmostEqual(result[0] / expected, 1., places=10)

    ## @brief Reject an unresolved singular crossing instead of recording a zero count.
    def test_stationary(self):
        with self.assertRaises((ValueError, np.linalg.LinAlgError)):
            nonlinear.crossings(lambda states, seconds: states, np.zeros((1, 3)), np.eye(3)[:, :2],
                                np.zeros(2), 0., .1, 4)


## @brief Confirm that the new check preserves independent outcomes and the original failures.
class NonlinearScore(unittest.TestCase):
    ## @brief Use a solved synthetic crossing to isolate the per-row comparison logic.
    # @param native C++ integrated count or an intentionally corrupted observation.
    # @param octave Independent engine count.
    # @param rotated Alternate integral after changing the solved directions.
    # @return Per-row status at a fixed nonlinear count of 2e-10.
    def score(self, native=2e-10, octave=1.99e-10, rotated=2e-10):
        ## @brief Supply the minimal structure of a successful correlated automatic call.
        def call(value):
            return dict(name="rawDefault", status="returned", density=True, pc=value,
                        stages=[{}, {}, dict(name="integrated", success=True, nc=value)])

        runs = [dict(count=value) for value in (2e-10, 2e-10, rotated, 2e-10)]
        return nonlinear.comparisons(call(native), call(octave), runs)

    ## @brief Matching the nonlinear integral leaves the two discrepant engine comparisons visible.
    def test_separate_outcomes(self):
        result = self.score()
        self.assertTrue(all(result["checks"].values()))
        self.assertFalse(result["octave_vs_nonlinear"]["within"])
        self.assertFalse(result["native_vs_octave"]["within"])

    ## @brief A 0.2% error fails even when the original inclusive policy decisions agree.
    def test_changed_native(self):
        result = self.score(native=2.004e-10)
        self.assertTrue(result["checks"]["decisions"])
        self.assertFalse(result["checks"]["native"])
        self.assertFalse(result["native_vs_nonlinear"]["within"])

    ## @brief An unstable coordinate change fails even if the final count matches C++.
    def test_unstable_rotation(self):
        result = self.score(rotated=2.0002e-10)
        self.assertTrue(result["checks"]["native"])
        self.assertFalse(result["checks"]["rotation"])
