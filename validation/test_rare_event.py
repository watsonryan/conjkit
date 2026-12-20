## @file test_rare_event.py
# @brief Check importance weights, orbital contacts and pinned row identity.
# @author Watson
import math
from pathlib import Path
import tempfile
import unittest

if __package__:
    from . import rare_event as rare
else:
    import rare_event as rare

## @brief Optional dependency for numerical tests.
np = rare.np


## @brief Prevent substitutions and preserve the original failed comparison.
class SourceIdentity(unittest.TestCase):
    ## @brief Missing and altered CDMs cannot supply a row 45 estimate.
    def test_missing_and_altered(self):
        with tempfile.TemporaryDirectory() as directory:
            fixtures = Path(directory)
            with self.assertRaises(rare.compare.ReferenceUnavailable):
                rare.model(fixtures)
            name = rare.parity.roster()[45]["message"] + ".cdm"
            (fixtures / name).write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                rare.model(fixtures)


## @brief Verify the proposal and weighted sample statistics independently of orbit dynamics.
@unittest.skipIf(np is None, "optional importance sampling requires NumPy")
class ImportanceSampling(unittest.TestCase):
    ## @brief The ratio includes both mixture components even for target draws.
    def test_density_ratio(self):
        center = np.array([-3., 2.])
        sigma = np.array([.001, .25])
        z = np.array([[0., 0.], [-3., 2.], [-3.001, 2.5]])
        expected = []
        for row in z:
            prior = math.exp(-.5 * (row @ row))
            delta = (row - center) / sigma
            local = math.exp(-.5 * (delta @ delta)) / np.prod(sigma)
            expected.append(prior / (.05*prior + .95*local))
        np.testing.assert_allclose(rare.weights(z, center, sigma), expected, rtol=1e-13)

    ## @brief Zero contributions count in the denominator and in the variance.
    def test_moments(self):
        terms = np.array([[0., .2], [.3, 0.]])
        result = rare.moments(terms)
        self.assertAlmostEqual(result["estimate"], .125)
        self.assertAlmostEqual(result["standard_error"], math.sqrt(.0675/12))
        self.assertAlmostEqual(result["batch_standard_error"], .025)
        self.assertAlmostEqual(result["event_ess"], .25/.13)
        self.assertAlmostEqual(result["max_event_share"], .6)
        for bad in (0., np.nan, -.1, 21.):
            with self.assertRaises(ValueError):
                rare.moments(np.full((2, 2), bad))

    ## @brief Both fixed-seed controls exercise the full sampling and weighting path.
    def test_calibration(self):
        for control in rare.controls():
            self.assertTrue(control["within_five_se"])
            self.assertLess(control["standard_error"], .01*control["exact"])
            self.assertGreater(control["event_ess"], 10000)
            self.assertEqual(control["draws"], 65536)


## @brief Resolve analytical circular encounters on a closed finite interval.
@unittest.skipIf(np is None, "optional orbital check requires NumPy")
class OrbitalContacts(unittest.TestCase):
    ## @brief Two polar orbits have opposite velocities and meet at the specified epoch.
    # @param times Seconds to exact intersection for each pair.
    # @return Rows of paired equinoctial states.
    def circular(self, times):
        n = math.sqrt(rare.orbit.MU / 7000.**3)
        result = np.zeros((len(times), 12))
        result[:, 0] = result[:, 6] = n
        result[:, 4], result[:, 10] = 1., -1.
        result[:, 11] = -2*n*np.array(times)
        return result

    ## @brief Analytical distance at either endpoint is twice the radius times sine of phase.
    def test_start_interior_and_end(self):
        pairs = self.circular([-1.001, -1.0001, 0., .51, 1.0001, 1.001])
        hits = rare.contact(pairs, .007, (-1., 1.))
        np.testing.assert_array_equal(hits, [False, True, True, True, True, False])

    ## @brief Degenerate motion and unresolved tangencies must never silently become misses.
    def test_unresolved(self):
        pair = self.circular([0.])
        for radius, window in ((0., (-1., 1.)), (.007, (1., -1.))):
            with self.assertRaises(ValueError):
                rare.contact(pair, radius, window)
        pair[:, 6:] = pair[:, :6]
        with self.assertRaises(ValueError):
            rare.contact(pair, .007, (-1., 1.))
        pair = self.circular([1.001])
        radius = 14000.*math.sin(pair[0, 0]*.001)
        with self.assertRaises(ValueError):
            rare.contact(pair, radius, (-1., 1.))
