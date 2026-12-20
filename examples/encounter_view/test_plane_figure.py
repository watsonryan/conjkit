## @file test_plane_figure.py
# @brief Protect encounter-plane geometry, precision and scope in the offline figure.
# @author Watson
from copy import deepcopy
import math
import unittest

import view
import plane_figure


## @brief Construct the rounded observations and the resolved plane of the centered demonstration.
# @return Local synthetic record with the Foster estimate one binary64 step below the others.
def example():
    value = 0.3934693402873666
    rows = [dict(ordinal=i, method="conjkit.pc."+name, required=True, status="computed",
                 quantity="plane_pc", value=v)
            for i, (name, v) in enumerate((("disk", value), ("elrod", value),
                                            ("foster.circle", 0.3934693402873665)))]
    model = dict(radius_m=10., mean_m=[0., 0.], covariance_m2=[[100., 0.], [0., 100.]],
                 source="encounter_plane", requests=[dict(options={}) for _ in rows])
    return dict(manifest=dict(resolved=model), rows=rows, coverage=dict(complete=True))


## @brief Exercise rendering only, without loading native methods or trajectory sources.
class PlaneFigure(unittest.TestCase):
    ## @brief Load the same no-TeX printing environment as the publication command.
    def setUp(self):
        self.addCleanup(view.mpl.rcParams.update, view.mpl.rcParams.copy())
        view.style()
        view.mpl.rcParams["text.parse_math"] = False

    ## @brief Verify vector page and read the printed labels.
    # @param run Synthetic scientific observations.
    # @return All page labels in figure order.
    def render(self, run):
        labels = []
        for title, fig in plane_figure.figures(run):
            with self.subTest(title=title):
                try:
                    view.preflight(fig)
                    self.assertAlmostEqual(fig.get_figwidth(), 7.16)
                    self.assertEqual(fig.axes[0].get_aspect(), 1.)
                    for artist in fig.findobj(view.mpl.text.Text):
                        if artist.get_visible() and artist.get_text():
                            self.assertGreaterEqual(artist.get_fontsize(), 8)
                            labels.append(artist.get_text())
                finally:
                    view.plt.close(fig)
        return labels

    ## @brief The printed values must round-trip to the saved binary64 values.
    def test_centered(self):
        run = example()
        original = deepcopy(run)
        labels = self.render(run)
        self.assertEqual(labels.count("0.3934693402873666"), 2)
        self.assertIn("0.3934693402873665", labels)
        self.assertIn("−1", labels)
        self.assertIn("0", labels)
        self.assertEqual(run, original)

    ## @brief Keep the physical disk at the origin when the supplied Gaussian is offset and tilted.
    def test_offset(self):
        run = example()
        run["manifest"]["resolved"].update(
            mean_m=[17., -9.], covariance_m2=[[25., -12.], [-12., 16.]], radius_m=3.)
        self.render(run)
        _, fig = next(plane_figure.figures(run))
        self.addCleanup(view.plt.close, fig)
        ax = fig.axes[0]
        disk, = [patch for patch in ax.patches if isinstance(patch, view.Circle)]
        self.assertEqual(tuple(disk.center), (0., 0.))
        self.assertEqual(disk.radius, 3.)
        contour, = [line for line in ax.lines if line.get_gid() == "sigma-1"]
        for x, y in zip(*contour.get_data()):
            u, v = x - 17., y + 9.
            self.assertAlmostEqual((16*u*u + 24*u*v + 25*v*v) / 256., 1., places=11)

    ## @brief Never compare sample fractions, covariance adjustments, other shapes or absent values to a disk.
    def test_scopes(self):
        run = example()
        run["manifest"]["resolved"]["requests"][2]["options"]["minimum_variance_m2"] = 1.
        for i, (name, metric) in enumerate((
                ("conjkit.pc.principal_equal_area_square", "plane_pc"),
                ("conjkit.pc.foster.square", "plane_pc"),
                ("conjkit.sampling.disk", "sample_fraction"),
                ("conjkit.scaling.global_bound", "upper_bound"),
                ("$denied$"+'x'*150, "unavailable")), 3):
            run["manifest"]["resolved"]["requests"].append(dict(options={}))
            row = dict(run["rows"][2], ordinal=i, method=name, quantity=metric)
            if metric == "sample_fraction":
                row.update(limits=[.36, .44], hits="4", trials="10")
            if metric == "unavailable":
                row.update(required=False, value=None, status="reference_only")
            run["rows"].append(row)
        labels = self.render(run)
        self.assertNotIn("−1", labels)
        for expected in ("optional", "square", "fraction", "bound", "reference only", "0.36", "0.44"):
            self.assertIn(expected, " ".join(labels).lower())

    ## @brief Confirm scale conversion, repeated requests, null values and both signs of an offset.
    def test_extremes(self):
        run = example()
        run["rows"][1]["value"] = math.nextafter(run["rows"][0]["value"], 1.)
        run["rows"][2].update(status="calculation_failure", value=None)
        run["coverage"]["complete"] = False
        for unit in (1e-8, 900., 1e10):
            run["manifest"]["resolved"].update(
                radius_m=unit, mean_m=[unit, 0.], covariance_m2=[[unit**2, 0.], [0., unit**2]])
            labels = self.render(run)
            self.assertIn("+1", labels)
            self.assertIn("calculation failure", " ".join(labels).lower())

    ## @brief Bad geometry must never become a plausible picture.
    def test_invalid(self):
        for delta in (dict(covariance_m2=[[1., 1.1], [1.1, 1.]]), dict(radius_m=0.),
                      dict(covariance_m2=[[1., 0.], [1., 1.]]), dict(mean_m=[math.nan, 0.])):
            run = example()
            run["manifest"]["resolved"].update(delta)
            with self.assertRaises(ValueError):
                next(plane_figure.figures(run))
