## @file test_hall_coefficients.py
# @brief Independent radial flux, angular integration and symmetric attribution controls.
# @author Watson
import math
import unittest

if __package__:
    from . import hall_coefficients as diagnostic
else:
    import hall_coefficients as diagnostic

## @brief Optional NumPy dependency.
np = diagnostic.np


## @brief Check averaging over order-sensitive coefficient substitutions.
class Contributions(unittest.TestCase):
    ## @brief Pair interactions are divided equally and independent changes retain their sign.
    def test_order(self):
        values = [10.+(2 if i & 1 else 0)-(3 if i & 4 else 0)+(6 if i & 5 == 5 else 0)
                  for i in range(16)]
        parts = diagnostic.contributions(values)
        self.assertEqual(list(parts.values()), [5., 0., 0., 0.])
        self.assertEqual(math.fsum(parts.values()), values[-1]-values[0])

    ## @brief Refuse incomplete, negative and nonfinite profiles before arithmetic.
    def test_invalid(self):
        for bad in ([1.]*15, [1.]*15+[math.nan], [1.]*15+[-1.]):
            with self.assertRaises(ValueError):
                diagnostic.contributions(bad)


## @brief Independently verify angular integration and bit ordering in the coefficient study.
@unittest.skipIf(np is None, "optional flux check requires NumPy")
class Angular(unittest.TestCase):
    ## @brief The rule integrates a constant and the rotationally invariant second moment.
    def test_moments(self):
        axes, weights = diagnostic.surface(np.array([3., 4., -5.]), 8)
        self.assertAlmostEqual(math.fsum(weights), 4*math.pi, places=13)
        np.testing.assert_allclose(np.linalg.norm(axes, axis=0), 1., rtol=1.e-14, atol=0.)
        np.testing.assert_allclose((axes*weights) @ axes.T, np.eye(3)*4*math.pi/3,
                                   rtol=1.e-14, atol=1.e-14)

    ## @brief Isotropic zero-drift Gaussian speed has a closed one-sided mean on every normal.
    def test_radial(self):
        radius = .7
        axes, weights = diagnostic.surface(np.array([1., 0., 0.]), 12)
        moments = [(np.zeros(3), q*np.eye(3), (np.zeros(3), np.zeros((3, 3))), v*np.eye(3))
                   for q, v in [(1., 1.), (4., 9.)]]
        values = diagnostic.flux(moments, radius, axes, weights)
        for mask, value in enumerate(values):
            variance = 4. if mask & 2 else 1.
            sigma = 3. if mask & 8 else 1.
            expected = radius**2*math.exp(-radius**2/(2*variance))*sigma/(math.pi*variance**1.5)
            self.assertLess(abs(value/expected-1.), 1.e-13)

    ## @brief A noncentral drifting example must preserve both full endpoint rates.
    def test_endpoint(self):
        angles = diagnostic.surface(np.array([1., -2., .5]), 16)
        models = []
        for scale in (.25, .8):
            position = np.array([.1, -.1, .3])*scale
            velocity = np.array([2., 3., -1.])*scale
            block = np.diag([1., 2., 3.])*scale
            slope = np.array([[.5, .1, -.3], [.4, .8, .1], [.1, .2, .3]])*scale
            models.append((position, block, (velocity, slope), np.eye(3)))
        rates = diagnostic.flux(models, 1., *angles)
        for mask, (position, block, (velocity, slope), residual) in zip((0, 15), models):
            mean = np.r_[position, velocity+slope @ position]
            cross = slope @ block
            full = np.block([[block, cross.T], [cross, residual+cross @ slope.T]])
            expected = diagnostic.geometry.inward(mean, full, *angles, 1.)
            self.assertLess(abs(rates[mask]/expected-1.), 1.e-13)


if __name__ == "__main__":
    unittest.main()
