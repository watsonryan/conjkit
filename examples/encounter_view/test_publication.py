## @file test_publication.py
# @brief Test diagnostic labels and honest treatment of unresolved support in printed studies.
# @author Watson
import copy
import os
from pathlib import Path
import tempfile
import unittest

import saved_study as saved
import view


## @brief Reuse immutable native results with no orbit calculator.
@unittest.skipUnless(os.getenv("CONJKIT_SAVED_STUDIES"), "requires saved studies")
class Publication(unittest.TestCase):
    ## @brief Check one supplied archive using its fixture seal.
    # @param name Fixture directory.
    # @return Verified study.
    def fixture(self, name):
        root = Path(os.environ["CONJKIT_SAVED_STUDIES"])/name
        return saved.load(root, saved.digest((root/"checksums.json").read_bytes()))

    ## @brief Require direct print comparisons on one sheet for each short example.
    def test_sheet(self):
        for name in ("transfer", "partial"):
            with self.subTest(name=name), view.mpl.rc_context():
                view.style()
                run = self.fixture(name)
                pages = list(saved.figures(run))
                for _, fig in pages:
                    self.addCleanup(view.plt.close, fig)
                    view.preflight(fig)
                self.assertEqual(len(pages), 1)
                fig = pages[0][1]
                self.assertAlmostEqual(fig.get_figwidth(), 7.16)
                self.assertLessEqual(fig.get_figheight(), 8.8)
                labels = [t.get_text() for t in fig.findobj(view.mpl.text.Text)]
                for value in ("A / B", "A / C", "2 removed", "1 introduced", "0.786939"):
                    self.assertIn(value, labels)
                self.assertEqual(labels.count("Unavailable"), 2 if name == "partial" else 0)
                self.assertEqual(labels.count("0.393469"), 3 if name == "partial" else 4)
                self.assertEqual(sum("Missing covariance" in s for s in labels),
                                 1 if name == "partial" else 0)

    ## @brief Keep actions ahead of the archive with a readable absolute origin and no false clearance.
    def test_brief(self):
        for name in ("transfer", "partial"):
            page = saved.page(self.fixture(name), [])
            self.assertIn("2025-01-01 00:00:00", page[:10000])
            self.assertIn("UTC", page[:10000])
            self.assertLess(page.index("1 introduced"), page.index("Archive input validity"))
            self.assertIn("2 removed", page[:10000])
            self.assertIn("Screening radius", page)
            self.assertIn("No maneuver authorization", page)
            self.assertIn("<details", page)
            self.assertNotIn("<script", page)
            if name == "partial":
                self.assertIn("Missing covariance", page[:10000])
                self.assertIn("3–4 ms", page[:10000])
                self.assertIn("A / C", page.partition("<aside>")[0])
                self.assertIn("3–4 ms", page.partition("<aside>")[0])

    ## @brief Test a literal identifier with markup and math delimiters.
    def test_escape(self):
        run = copy.deepcopy(self.fixture("transfer"))
        for g in run['coverage']['geometry']:
            g["primary"] = '<script>$bad$'
        self.assertNotIn("<script", saved.page(run, []))

    ## @brief Publish separate raster files, captions, offline HTML and a print PDF.
    def test_exports(self):
        source = Path(os.environ["CONJKIT_SAVED_STUDIES"])/"transfer"
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp)/"paper"
            saved.render(source, dest, saved.digest((source/"checksums.json").read_bytes()))
            from PIL import Image
            with Image.open(dest/"figure-01.png") as image:
                self.assertGreaterEqual(image.size[0], 4295)
                self.assertAlmostEqual(image.info["dpi"][0], 600, delta=.01)
            self.assertIn("inward entries", (dest/"captions.txt").read_text())

    ## @brief A discontinuity at one epoch must leave each valid integration interval visible.
    def test_transition_only(self):
        run = self.fixture("transfer")
        row = next(r for r in run["rows"] if r["quantity"] == "expected_inward_entries")
        epoch = row["segments"][2]["begin_ns"]
        row.update(value=None, status="unsupported_transition",
                   transitions=[dict(epoch_ns=epoch, object="1", status_code=9)])
        saved.verify_intervals(row)
        _, fig = next(saved.figures(run))
        self.addCleanup(view.plt.close, fig)
        self.assertFalse(any(p.get_hatch() for p in fig.axes[0].patches))
        self.assertTrue(any(line.get_marker() == "X" and list(line.get_xdata()) == [2]
                            for line in fig.axes[0].lines))
        page = saved.page(run, [])
        self.assertIn("Transition at 2 ms", page)
        self.assertIn("Transition evidence", page)
        self.assertIn(str(epoch), page)

    ## @brief Keep the nanosecond difference at a modern epoch and suppress invalid groupings.
    def test_axis(self):
        run = self.fixture("transfer")
        chart = saved.campaign_figure
        groups, _ = chart.paired(run)
        origin = chart.scale_for(run["coverage"]["geometry"])
        self.assertEqual(chart.elapsed(origin[0]+1, origin), "0.000001")
        counts = {r["pair_digest"]:r for r in run["rows"] if r["quantity"]=="expected_inward_entries"}
        self.assertTrue(chart.aligned(groups, counts, origin))
        next(iter(counts.values()))["segments"].pop()
        self.assertFalse(chart.aligned(groups, counts, origin))
