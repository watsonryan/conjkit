## @file test_141560e.py
# @brief Check frozen inventory, validity boundaries, unavailable evidence and optional rate isolation.
# @author Watson
from copy import deepcopy
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import history
import review
import view


## @brief Frozen synthetic receipt archive.
DEMO = Path(__file__).with_name("demo")


## @brief Verify the installed CDM exporter and downstream offline publication.
@unittest.skipUnless(os.environ.get("CONJKIT_VIEW"), "set CONJKIT_VIEW to the CDM exporter")
class Viewer(unittest.TestCase):
    ## @brief Obtain the same native evidence used by the ordinary report path.
    @classmethod
    def setUpClass(cls):
        ## @brief Path to the installed encounter calculator.
        cls.driver = os.environ["CONJKIT_VIEW"]
        ## @brief Synthetic noon receipt snapshot.
        cls.noon = history.load(DEMO/"history.json", cls.driver)

    ## @brief Retain the exact visible message inventory across both cutoffs.
    def test_inventory(self):
        earlier = history.load(DEMO/"history.json", self.driver, "2024-02-28T09:00:00Z")
        for fleet, receipts in [(self.noon, 16), (earlier, 12)]:
            self.assertEqual(len(fleet["events"]), 5)
            self.assertEqual(sum(len(e["revisions"]) for e in fleet["events"]), receipts)
            self.assertTrue(fleet["complete"])

    ## @brief Check message age and the supplied deadline at each adjacent nanosecond.
    def test_age_and_review(self):
        event = next(e for e in self.noon["events"] if e["id"] == "TEST-1A")
        self.assertEqual(event["expires"], "2024-02-28T17:15:00Z")
        self.assertEqual(event["age_ns"], "2700000000000")
        self.assertEqual(event["review_by"], "2024-02-28T20:00:00Z")
        for delta in [-1, 0, 1]:
            now = history.utc_ns(event["expires"]) + delta
            updated = history.schedule(event, event["revisions"], self.noon, now)
            self.assertEqual(updated["current"], delta < 0)
            self.assertEqual(updated["refresh_by_review"], delta < 0)
            now = history.utc_ns(event["review_by"]) + delta
            updated = history.schedule(event, event["revisions"], self.noon, now)
            self.assertEqual(updated["priority"], "Overdue" if delta >= 0 else "Escalate")
            deadline = history.utc_text(history.utc_ns(event["expires"]) + delta)
            updated = history.schedule(dict(event, review_by=deadline), event["revisions"],
                                       self.noon, history.utc_ns(self.noon["as_of"]))
            self.assertEqual(updated["refresh_by_review"], delta >= 0)

    ## @brief Freeze a zero-speed receipt while retaining the trusted provider record and bytes.
    def test_unavailable(self):
        with tempfile.TemporaryDirectory() as root:
            folder = Path(root)/"demo"
            shutil.copytree(DEMO, folder)
            manifest = folder/"history.json"
            doc = json.loads(manifest.read_text())
            receipt = doc["events"][0]["revisions"][-1]
            cdm = folder/receipt["file"]
            raw = cdm.read_bytes().replace(b"Y_DOT = -7500", b"Y_DOT = 7500").replace(
                b"OBJECT = OBJECT1", b"COLLISION_PROBABILITY = 0.2\n"
                b"COLLISION_PROBABILITY_METHOD = SYNTHETIC\nOBJECT = OBJECT1")
            cdm.write_bytes(raw)
            with self.assertRaisesRegex(ValueError, "digest"):
                history.load(manifest, self.driver)
            receipt["sha256"] = hashlib.sha256(raw).hexdigest()
            manifest.write_text(json.dumps(doc))
            motion = {}
            fleet = history.load(manifest, self.driver, motion=motion)
            self.assertFalse(fleet["complete"])
            self.assertEqual((len(fleet["events"]), fleet["unresolved"]), (5, 1))
            target = next(e["latest"] for e in fleet["events"] if e["id"] == "TEST-1A")
            self.assertEqual((target["provider_pc"], target["provider_method"]), ("0.2", "SYNTHETIC"))
            self.assertEqual((target["status"], target["reason"]), ("unavailable", "slow_encounter"))
            self.assertEqual(target["source"].encode("ascii"), raw)
            self.assertIsNone(target["pc"])
            self.assertIsNone(target["miss_m"])
            self.assertNotIn(target["sha256"], motion)
            with patch("subprocess.run", side_effect=AssertionError("solver invoked")):
                dest = Path(root)/"offline"
                saved = Path(root)/"saved.json"
                saved.write_text(json.dumps(dict(fleet=fleet)))
                checksum = hashlib.sha256(saved.read_bytes()).hexdigest()
                self.assertEqual(review.main(["--saved-review", str(saved), "--sha256", checksum,
                                              "--out", str(dest)]), 0)
                self.assertTrue((dest/"review.pdf").read_bytes().startswith(b"%PDF"))
                self.assertIn("slow_encounter", (dest/"review.html").read_text())
                self.assertEqual(fleet, json.loads((dest/"review.json").read_text())["fleet"])

    ## @brief A zero cross block keeps the plane under review and prevents orbital work.
    def test_velocity_review(self):
        raw = (DEMO/"cdms"/"TEST-1A-06.cdm").read_bytes()
        selected = view.snapshot(raw, self.driver, 37, False, 30.)
        requested = view.snapshot(raw, self.driver, 37, False, 30., rate_samples=8193)
        self.assertEqual(requested["selected_sha256"], selected["selected_sha256"])
        self.assertTrue(requested["review"])
        self.assertIn("covariance", view.issues(requested))
        self.assertEqual(requested["method"], 10)
        self.assertIsNotNone(requested["pc"])
        series = requested["diagnostic"]
        self.assertEqual(series["status"], "failed")
        self.assertIsNone(series["rate_work"])
        self.assertEqual(series["rates"], [])
        review.verify_rates(series, requested["selected_record"])

    ## @brief A requested diagnostic, even a failed one, leaves the selected record intact.
    def test_selection(self):
        raw = (DEMO/"cdms"/"TEST-1A-06.cdm").read_bytes()
        # Give both synthetic objects a radial position–velocity covariance of 1 m²/s.
        raw = raw.replace(b"CRDOT_R = 0 ", b"CRDOT_R = 1 ")
        self.assertEqual(raw.count(b"CRDOT_R = 1 "), 2)
        records = [view.snapshot(raw, self.driver, 37, False, 30., rate_samples=n)
                   for n in (None, 8193, 1)]
        self.assertEqual([r["diagnostic"]["status"] for r in records], ["disabled", "present", "failed"])
        self.assertEqual(len({r["diagnostic"]["id"] for r in records}), 3)
        self.assertEqual(len({r["selected_sha256"] for r in records}), 1)
        self.assertEqual(records[0]["selected_record"]["sigma_major_m"], 31.)
        self.assertEqual(records[0]["selected_record"]["sigma_minor_m"], 30.)
        self.assertAlmostEqual(records[0]["selected_record"]["area95_m2"], 17505.14913505746, places=9)
        self.assertFalse(records[0]["forced"])
        self.assertEqual(records[0]["rates"], [])
        self.assertTrue(records[1]["rates"])
        self.assertEqual(records[2]["rates"], [])
        self.assertIsNone(records[0]["diagnostic"]["rate_work"])
        successful, failed = (r["diagnostic"]["rate_work"] for r in records[1:])
        self.assertEqual(successful["samples"], len(records[1]["rates"]))
        self.assertGreater(successful["nodes"], 0)
        self.assertGreater(successful["refinements"], 0)
        self.assertEqual(successful["window_s"], records[1]["diagnostic"]["interval_s"])
        self.assertEqual(failed["samples"], 1)
        self.assertIsNone(failed["time_delta"])
        self.assertIsNone(records[2]["diagnostic"]["interval_s"])
        self.assertEqual(failed["window_s"], successful["window_s"])
        self.assertEqual(failed["origin_ns"], successful["origin_ns"])
        expected_epoch = history.utc_ns("2024-02-29T00:00:00Z") + 37 * history.NS
        self.assertEqual(successful["origin_ns"], str(expected_epoch))
        for record in records:
            review.verify_rates(record["diagnostic"], record["selected_record"])
        for key, wrong in (("origin_ns", str(expected_epoch + 1)), ("search_s", [0., 0.])):
            altered = deepcopy(records[1]["diagnostic"])
            altered["rate_work"][key] = wrong
            with self.assertRaisesRegex(ValueError, "scope"):
                review.verify_rates(altered, records[1]["selected_record"])
        self.assertEqual([x["attempted"] for x in records[0]["attempts"]],
                         [True, False, False, False])
        for rec in records:
            self.assertEqual(rec["selected_record"], records[0]["selected_record"])
            self.assertEqual(rec["pc"], records[0]["pc"])
            self.assertIn("scope", rec["diagnostic"])
            self.assertIn("max_samples", rec["diagnostic"])
            self.assertIn("samples", rec["diagnostic"])
            self.assertIn('"rate_status": "' + rec["diagnostic"]["status"] + '"', view.orbit_page([
                dict(selected=rec, alternative=None, cut=1e-4,
                     header=view.fields(raw)[0], objects=view.fields(raw)[1])]))

    ## @brief Compare saved native display coordinates against independent vector algebra.
    def test_native_geometry(self):
        raw = (DEMO/"cdms"/"TEST-1A-06.cdm").read_bytes()
        raw = raw.replace(b"CN_R = 0 ", b"CN_R = 100 ", 1)
        native = view.snapshot(raw, self.driver, 37, False, 30.)
        saved = native["display"]
        expected_mean, cov, axis = view.projection(native)
        self.assertEqual(saved["vertical"], axis)
        np.testing.assert_allclose(saved["mean_m"], expected_mean, atol=1e-12)
        for key, mass in (("contour50_m", .5), ("contour95_m", .95)):
            transform = np.asarray(saved[key])
            np.testing.assert_allclose(transform @ transform.T, -2 * math.log1p(-mass) * cov,
                                       rtol=1.e-13, atol=1.e-12)
        np.testing.assert_allclose(native["track_rtn_m"], view.rtn_track(native), atol=1e-12)
        np.testing.assert_allclose(native["distance_m"],
                                   np.linalg.norm(np.asarray(native["track"])[:, 1:], axis=1),
                                   rtol=1.e-13)
        event = dict(selected=native, alternative=None, cut=1e-4, override=True,
                     sha256=hashlib.sha256(raw).hexdigest(),
                     header=view.fields(raw)[0], objects=view.fields(raw)[1])
        with patch("view.rtn_track", side_effect=AssertionError("legacy track")), \
             patch("view.projection", side_effect=AssertionError("legacy projection")), \
             patch("view.contour", side_effect=AssertionError("legacy contour")):
            view.orbit_page([event])
            figure = view.draw(event)
            self.addCleanup(view.plt.close, figure)
            axes = figure.axes[0]
            for patch_artist in axes.patches:
                extent = patch_artist.get_extents().transformed(axes.transData.inverted())
                self.assertTrue(axes.get_xlim()[0] < extent.xmin < extent.xmax < axes.get_xlim()[1])
                self.assertTrue(axes.get_ylim()[0] < extent.ymin < extent.ymax < axes.get_ylim()[1])

    ## @brief Reject tampered evidence, broken rosters and altered comparisons.
    def test_saved(self):
        fleet = deepcopy(self.noon)
        with tempfile.TemporaryDirectory() as root:
            path = Path(root)/"review.json"

            ## @brief Freeze the current test payload including deliberately mutated versions.
            # @return Trusted digest of precisely the bytes written at this step.
            def save():
                path.write_text(json.dumps(dict(fleet=fleet)))
                return hashlib.sha256(path.read_bytes()).hexdigest()

            checksum = save()
            with patch("subprocess.run", side_effect=AssertionError("solver invoked")):
                restored, motion = review.saved(path, checksum)
                self.assertEqual(len(motion), 16)
                self.assertEqual(restored, {"fleet": fleet})
            path.write_bytes(path.read_bytes()+b" ")
            with self.assertRaisesRegex(ValueError, "digest"):
                review.saved(path, checksum)
            # A trusted hash cannot make an unsupported command plan valid input.
            path.write_text(json.dumps(dict(fleet=fleet, plan={"dv_mps": [0.01]})))
            with self.assertRaises(ValueError):
                review.saved(path, hashlib.sha256(path.read_bytes()).hexdigest())
            fleet["events"].append(fleet["events"][0])
            with self.assertRaisesRegex(ValueError, "roster"):
                review.saved(path, save())
            fleet["events"].pop()
            event = fleet["events"][0]
            event["current"] = not event["current"]
            with self.assertRaisesRegex(ValueError, "summary"):
                review.saved(path, save())
            event["current"] = not event["current"]
            revision = fleet["events"][0]["revisions"][0]
            for key, wrong in (("review", not revision["review"]),
                               ("method", "unverified"),
                               ("issues", ["injected"]),
                               ("stage_reasons", [{"issue": 31}])):
                with self.subTest(key=key):
                    previous, revision[key] = revision[key], wrong
                    with self.assertRaisesRegex(ValueError, "receipt"):
                        review.saved(path, save())
                    revision[key] = previous
            revision["selected_record"]["pc"] = 0.
            with self.assertRaisesRegex(ValueError, "digest"):
                review.saved(path, save())
            revision["selected_record"]["pc"] = revision["pc"]
            diagnostic = revision["diagnostic"]
            original = deepcopy(diagnostic)
            diagnostic["samples"] += 1
            diagnostic.pop("id")
            diagnostic["id"] = view.digest(diagnostic)
            with self.assertRaisesRegex(ValueError, "diagnostic"):
                review.saved(path, save())
            revision["diagnostic"] = original
            revision["diagnostic"]["status"] = "present"
            with self.assertRaisesRegex(ValueError, "digest"):
                review.saved(path, save())
