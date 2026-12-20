## @file test_hall_geometry.py
# @brief Exercise the independent local Hall diagnostic with synthetic mathematical controls.
# @author Watson
import math
import struct
import unittest

try:
    import numpy as np
except ImportError:
    ## @brief Skip only tests requiring the optional numerical dependency.
    np = None

if __package__:
    from . import hall_geometry as hall
else:
    import hall_geometry as hall


## @brief Keep Octave evidence tied to the pinned messages and the separate original comparison.
class StudyIdentity(unittest.TestCase):
    ## @brief A changed engine label or fixture digest invalidates an otherwise plausible pair.
    def test_study_identity(self):
        identity = dict(engine="octave", diagnostic_only=True, cara_commit=hall.compare.CARA_COMMIT)
        summary = dict(**identity, checks={"full": dict(capture="pass", cases=53, status="fail")})
        report = dict(**identity, mode="full", schema="conjkit-native-trace-1", count=53,
                      manifest_sha256=hall.compare.MANIFEST_SHA256, workbook_sha256="verified",
                      replay_sha256=hall.compare.REPLAY_SHA256, status="fail")
        hall.verify_identity(summary, report, "verified")
        with self.assertRaises(ValueError):
            hall.verify_identity(dict(summary, engine="matlab"), report, "verified")
        with self.assertRaises(ValueError):
            hall.verify_identity(summary, dict(report, manifest_sha256="0"*64), "verified")
        with self.assertRaises(ValueError):
            hall.verify_identity(summary, report, "changed")


## @brief Check derivatives, flux and time integration independently of the private study.
@unittest.skipIf(np is None, "optional Hall geometry check requires NumPy")
class HallGeometry(unittest.TestCase):
    ## @brief Preserve every epoch, including samples with a zero reference rate.
    def test_nonuniform_history(self):
        times = np.array([-2., -1., 2., 4.])
        observed = np.array([0., 2., 1., 0.])
        predicted = np.array([1., 2., 1., 0.])
        replay = hall.grid_comparison(times, observed, predicted)
        self.assertEqual(replay["count"], 7.)
        self.assertAlmostEqual(replay["relative_to_octave"], .5 / 6.5)
        self.assertAlmostEqual(replay["weighted_absolute_error"], .5 / 6.5)

    ## @brief Identical integrated counts can conceal an incorrect rate history.
    def test_cancellation(self):
        times = np.arange(3.)
        observed = np.array([1., 2., 1.])
        altered = np.array([2., 1., 2.])
        replay = hall.grid_comparison(times, observed, altered)
        self.assertEqual(replay["relative_to_octave"], 0.)
        self.assertAlmostEqual(replay["weighted_absolute_error"], 2./3.)

    ## @brief A failed solve or missing sample invalidates the corresponding comparison.
    def test_invalid_history(self):
        times, rates = np.arange(3.), np.ones(3)
        for bad in (np.array([0., 1., np.nan]), np.array([-1., 1., 2.]), rates[:2], rates[:, None]):
            with self.assertRaises(ValueError):
                hall.grid_comparison(times, rates, bad)
        for bad in (np.array([0., 0., 1.]), times[::-1], np.array([0., 1., np.inf])):
            with self.assertRaises(ValueError):
                hall.grid_comparison(bad, rates, rates)
        with self.assertRaises(ValueError):
            hall.grid_comparison(times, np.zeros(3), rates)

    ## @brief Circular equatorial motion has an analytic derivative with respect to longitude.
    def test_circular(self):
        radius = 7100.
        motion = math.sqrt(398600.4418 / radius**3)
        elements = np.array([motion, 0., 0., 0., 0., 0.])
        x, jacobian = hall.state_jacobian(elements, .5 * math.pi / motion)
        np.testing.assert_allclose(x, [0., radius, 0., -radius*motion, 0., 0.], atol=2e-12, rtol=1e-14)
        np.testing.assert_allclose(jacobian[:, 5], [-radius, 0., 0., 0., -radius*motion, 0.],
                                   atol=2e-12, rtol=1e-14)

    ## @brief Isotropic independent position and velocity give a constant surface flux.
    def test_sphere(self):
        radius, position_sigma, speed_sigma = .01, .025, .003
        covariance = np.diag([position_sigma**2] * 3 + [speed_sigma**2] * 3)
        axes = np.column_stack((np.eye(3), -np.eye(3)))
        weights = np.full(6, 4 * math.pi / 6)
        expected = (radius**2 * speed_sigma / (math.pi * position_sigma**3)
                    * math.exp(-.5 * (radius / position_sigma)**2))
        rate = hall.inward(np.zeros(6), covariance, axes, weights, radius)
        self.assertAlmostEqual(rate / expected, 1., places=13)

    ## @brief A drift toward the origin adds exactly the radial speed to the inward-minus-outward flux.
    def test_conditional_speed(self):
        axes, weights = np.eye(3), np.full(3, 4 * math.pi / 3)
        inward = np.block([[np.eye(3), -np.eye(3)], [-np.eye(3), 2*np.eye(3)]])
        outward = np.block([[np.eye(3), np.eye(3)], [np.eye(3), 2*np.eye(3)]])
        incoming = hall.inward(np.zeros(6), inward, axes, weights, 1.)
        outgoing = hall.inward(np.zeros(6), outward, axes, weights, 1.)
        surface_mass = 4 * math.pi * math.exp(-.5) / (2 * math.pi)**1.5
        self.assertAlmostEqual((incoming - outgoing) / surface_mass, 1., places=13)
        self.assertAlmostEqual(incoming / surface_mass,
                               .5*(1 + math.erf(1/math.sqrt(2))) + math.exp(-.5)/math.sqrt(2*math.pi),
                               places=13)

    ## @brief The local solver must reject unsupported eccentricity and unresolved geometry.
    def test_invalid_orbit(self):
        eccentric = np.array([.001, .01, 0., 0., 0., 0.])
        with self.assertRaises(ValueError):
            hall.state_jacobian(eccentric, 0.)
        mean = np.array([.001, 0., 0., 0., 0., 0.] * 2)
        with self.assertRaises(np.linalg.LinAlgError):
            hall.linearize(mean, np.zeros((12, 12)), 0.)

    ## @brief Shift and scale a normalized Gaussian to check weights and the time Jacobian.
    def test_integral(self):
        peak, width = -1513., 12.
        for n in hall.ORDERS:
            result = hall.integrate(lambda t: math.exp(-.5 * ((t - peak) / width)**2),
                                    peak, width, n)
            self.assertAlmostEqual(result / (width * math.sqrt(2 * math.pi)), 1., places=13)

    ## @brief A missing, extra, nonfinite or logical scalar must never populate a matrix.
    def test_matrix(self):
        key = ("rawDefault", "out.Nc3DInfo.Teph", "1", "1")
        good = ("double", struct.pack(">d", -12.).hex())
        for data in ({}, {key: ("logical", "1")}, {key: ("double", "7ff0000000000000")},
                     {key: good, key[:3] + ("2",): good}):
            with self.assertRaises(ValueError):
                hall.matrix(data, "Teph", 1, 1)
        self.assertEqual(hall.matrix({key: good}, "Teph", 1, 1)[0, 0], -12.)

    ## @brief A zero width or nonfinite node must invalidate the integral.
    def test_invalid_integral(self):
        for width, value in [(0., 1.), (math.nan, 1.), (1., math.inf), (1., -1.)]:
            with self.assertRaises(ValueError):
                hall.integrate(lambda _: value, 0., width, 10)
