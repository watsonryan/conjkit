## @file test_view.py
# @brief Check the plotted geometry, timing and native example using public inputs.
# @author Watson
import math
import os
from pathlib import Path
import unittest
import numpy as np
import view


## @brief Independent controls for encounter figures.
class View(unittest.TestCase):
    ## @brief A rotated Gaussian must keep its physical distances and joint probability mass.
    def test_contours(self):
        mu = np.array([8., -6.])
        cov = np.array([[10., 6.], [6., 10.]])
        for mass in (.5, .95):
            ellipse = view.contour(mu, cov, mass)
            delta = ellipse - mu
            d2 = np.sum(delta * np.linalg.solve(cov, delta.T).T, axis=1)
            np.testing.assert_allclose(d2, -2*math.log1p(-mass), rtol=1e-13)
        with self.assertRaises(ValueError):
            view.contour(mu, cov, 1.)
        with self.assertRaises(ValueError):
            view.contour(mu, np.diag([-1., 3.]), .95)

    ## @brief A consistent projection puts primary radial displacement on the vertical axis.
    def test_projection(self):
        record = dict(axes=[[1., 0., 0.], [0., 0., 1.]], state=[[3., 0., 0., 0., 1., 0.],
                      [6., 0., 4., 0., -1., 0.]], mean_m=[3., 4.], cov_m2=[[1., 0.], [0., 5.]])
        mu, cov, axis = view.projection(record)
        self.assertEqual(axis, "radial")
        self.assertAlmostEqual(mu[1], 3.)
        self.assertAlmostEqual(np.linalg.norm(mu), 5.)
        np.testing.assert_allclose(cov, [[5., 0.], [0., 1.]])

    ## @brief A radial relative velocity needs a different axis and an explicit label.
    def test_radial_velocity(self):
        record = dict(axes=[[0., 0., 1.], [0., 1., 0.]], state=[[3., 0., 0., 0., 1., 0.],
                      [3., 0., 4., -2., 1., 0.]], mean_m=[4., 0.], cov_m2=[[5., 0.], [0., 1.]])
        mu, cov, axis = view.projection(record)
        self.assertEqual(axis, "normal")
        self.assertAlmostEqual(mu[1], 4.)

    ## @brief The example uses inclusive comparisons and distinguishes absent estimates from zero.
    def test_status(self):
        self.assertEqual(view.side(None, .001), "Unavailable")
        self.assertEqual(view.side(0., .001), "Below")
        self.assertEqual(view.side(.001, .001), "At or above")

    ## @brief Preserve positive decimal tails and provider decisions near a binary rounding boundary.
    def test_provider(self):
        tiny = view.provider_pc({"COLLISION_PROBABILITY": "1e-350"})
        self.assertEqual(view.log_pc(tiny), -350.)
        self.assertEqual(view.sci(tiny), "1e-350")
        below = view.provider_pc({"COLLISION_PROBABILITY": "9.99999999999999999e-5"})
        self.assertEqual(float(below), .0001)
        self.assertEqual(view.side(below, "1e-4"), "Below")
        self.assertEqual(view.display_pc(below, "1e-4"), "< 1e-4")
        self.assertEqual(view.side(view.provider_pc({"COLLISION_PROBABILITY": ".0001"}),
                                   "1e-4"), "At or above")
        self.assertIsNone(view.provider_pc({}))
        for bad in ("-1", "1.1", "NaN"):
            with self.assertRaises(ValueError):
                view.provider_pc({"COLLISION_PROBABILITY": bad})

    ## @brief Transform the trajectory to fixed primary RTN axes without changing range.
    def test_track(self):
        rec = dict(state=[[3., 0., 0., 0., 0., 1.], [0., 0., 0., 0., 0., 0.]],
                   track=[[-2., 0., 1., 0.], [0., 2., 0., 3.], [2., 4., 1., -4.]])
        np.testing.assert_allclose(view.rtn_track(rec), [[-2., 0., 0., -1.], [0., 2., 3., 0.],
                                                          [2., 4., -4., -1.]])

    ## @brief Keep a supplemental model warning even when every probability is below the cut.
    def test_alternative_warning(self):
        rec = dict(method=10, review=False, applicability_review=False)
        alt = dict(rec, applicability_review=True)
        self.assertIn("review", view.highlight(rec, [(1, 2, 1e-7)], "1e-4", alt).lower())
        self.assertIn("review required", view.highlight(alt, [], None, rec).lower())

    ## @brief Escape markup from message labels and preserve fixed-time nominal positions.
    def test_orbit(self):
        event = dict(header={"TCA": "2021-12-19T23:50:30.881", "COLLISION_PROBABILITY": "7.9e-4"},
                     alternative=None, cut="1e-4",
                     objects=[{"OBJECT_NAME": "</script>!", "OBJECT_DESIGNATOR": "01"},
                              {"OBJECT_DESIGNATOR": "02"}],
                     selected=dict(radius_m=3., nc=None, peak_s=None, forced=True,
                                   pc=.0002, shared=False, method=10, review=True, applicability_review=True,
                                   state=[[1., 0., 0., 0., 1., 0.], [1., 1., 0., 0., -1., 0.]],
                                   track=[[-1., 0., 3., 0.], [0., 0., 1., 0.], [1., 0., -1., 0.]]))
        html = view.orbit_page([event])
        self.assertNotIn("</script>!", html)
        self.assertNotIn("/*CONJKIT_DATA*/", html)
        self.assertIn("2021-12-19", html)
        self.assertIn("2e-4", html)
        self.assertIn("7.9e-4", html)
        self.assertIn("Model review required", html)

    ## @brief A clipped tail or unresolved rate cannot be drawn as a measured zero or interpolated.
    def test_gaps(self):
        t, y = view.rates(dict(rates=[[-2, 0], [-1, 1], [0, 0], [1, 2]],
                               underflow=[True, False, True, False]))
        self.assertTrue(np.isnan(y[[0, 2]]).all())
        np.testing.assert_array_equal(y[[1, 3]], [1., 2.])
        with self.assertRaises(ValueError):
            view.rates(dict(rates=[[1, 2], [0, 1]], underflow=[False, False]))

    ## @brief Validate the packaged single-message example through the C++ executable.
    @unittest.skipUnless(os.environ.get("CONJKIT_VIEW"), "set CONJKIT_VIEW to the built example")
    def test_synthetic(self):
        raw = (Path(__file__).resolve().parents[1] / "synthetic.cdm").read_bytes()
        record = view.snapshot(raw, os.environ["CONJKIT_VIEW"], 37, False, 30., rate_samples=8193)
        self.assertAlmostEqual(record["miss_m"], 137., places=6)
        self.assertEqual(record["speed_mps"], 15000.)
        self.assertEqual(record["radius_m"], 30.)
        self.assertTrue(7.33e-5 < record["pc"] < 7.35e-5)
        self.assertTrue(record["forced"])
        self.assertEqual(view.fields(raw)[0]["COLLISION_PROBABILITY"], "1.00E-04")
        track = np.array(record["track"])
        np.testing.assert_allclose(track[np.argmin(abs(track[:, 0]))], [0., 137., 0., 0.], atol=1e-7)
        with self.assertRaises(ValueError):
            view.snapshot(raw, os.environ["CONJKIT_VIEW"], 37, True, 30.)

    ## @brief Use the native overall review state and display unresolved covariance evidence.
    def test_selector_reasons(self):
        issue = dict(stage=0, impact=1, issue=3, state=9, resolved_by=None)
        rec = dict(method=10, review=True, applicability_review=True,
                   selector_revision="conjkit-sequence-v3", reasons=[issue])
        self.assertTrue(view.needs_review(rec))
        self.assertIn("covariance", view.highlight(rec, [], None))
        issue["resolved_by"] = 2
        rec["review"] = False
        self.assertFalse(view.needs_review(rec))
        self.assertNotIn("covariance", view.issues(rec))
        rec.pop("selector_revision")
        self.assertTrue(view.needs_review(rec))
        rec["applicability_review"] = False
        self.assertTrue(view.needs_review(rec))
