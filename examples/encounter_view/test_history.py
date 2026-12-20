## @file test_history.py
# @brief Independent time, association, Gaussian and scheduling controls for the review queue.
# @author Watson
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


## @brief Standalone synthetic KVN archive.
DEMO = Path(__file__).with_name("demo")


## @brief Check exact UTC and duration arithmetic without invoking an external driver.
class Time(unittest.TestCase):
    ## @brief Test leap day, ordinal input and a nanosecond interval across midnight.
    def test_round_trip(self):
        epoch = history.utc_ns("2024-060T00:00:00Z")
        self.assertEqual(history.utc_text(epoch), "2024-02-29T00:00:00Z")
        self.assertEqual(history.utc_ns("2024-02-28T23:59:59.999999999Z"), epoch - 1)
        self.assertEqual(history.utc_text(epoch + 123), "2024-02-29T00:00:00.000000123Z")
        for bad in ("2023-366T12:00:00Z", "2016-12-31T23:59:60Z", "2024-01-01T00:00:00",
                    "2024-02-28T00:00:00.0000000001Z", "2024-02-28T02:00:00+02:00"):
            with self.assertRaises(ValueError, msg=bad):
                history.utc_ns(bad)


## @brief Exercise the manifest and replay boundaries with controlled native outputs.
class Replay(unittest.TestCase):
    ## @brief Use private copies of the message bytes and a controlled binary64 probability.
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        root = Path(directory.name)
        shutil.copytree(DEMO / "cdms", root / "cdms")
        ## @brief Path to the staged study configuration.
        self.path = root / "history.json"
        ## @brief Mutable copy of the public receipt manifest.
        self.data = json.loads((DEMO / self.path.name).read_text())
        self.data["events"] = self.data["events"][:1]
        ## @brief Selected event under test.
        self.event = self.data["events"][0]
        ## @brief Original revision sequence.
        self.rows = self.event["revisions"]
        for row in self.rows:
            row.pop("sha256", None)  # Some tests change the archived text.
        mock = patch("history.view.snapshot", return_value=dict(
            method=10, pc=1e-4, review=False, applicability_review=False, miss_m=300.,
            status="present", selector_revision="conjkit-sequence-v3",
            sigma_major_m=3., sigma_minor_m=1., area95_m2=56.4682230163144,
            radius_m=30., cov_m2=[[5., 4.], [4., 5.]]))
        ## @brief Controlled native snapshot used only by the replay unit tests.
        self.driver = mock.start()
        self.addCleanup(mock.stop)

    ## @brief Rebuild one replay from the test archive at an optional UTC cutoff.
    # @param cutoff Inclusive delivery instant.
    # @return Complete queue including the current revision of each visible event.
    def run_view(self, cutoff=None):
        self.path.write_text(json.dumps(self.data))
        return history.load(self.path, "unused", as_of=cutoff)

    ## @brief Future files and future identity conflicts cannot influence a replay.
    def test_cutoff(self):
        exact = "2024-02-28T11:30:00Z"
        visible = self.run_view(exact)
        self.assertEqual(visible["events"][0]["latest"]["revision"], 6)
        before = "2024-02-28T11:29:59.999999999Z"
        self.rows[-1].update(file="absent.cdm", revision=5)
        self.data["events"].append(dict(self.event, revisions=[self.rows[-1]]))
        self.driver.reset_mock()
        actual = self.run_view(before)
        self.assertEqual(self.driver.call_count, 5)
        self.assertEqual(len(actual["events"]), 1)
        self.assertEqual(actual["events"][0]["latest"]["revision"], 5)
        self.assertNotIn("TEST-1A-06", json.dumps(actual))
        self.assertEqual(self.run_view("2024-02-25T12:00:00Z")["events"], [])

    ## @brief Late deliveries never replace a newer revision. Preserve the decimal provider tail.
    def test_late(self):
        self.rows[-2]["received"] = "2024-02-28T11:50:00Z"
        path = self.path.parent / self.rows[-1]["file"]
        path.write_text(path.read_text().replace("OBJECT = OBJECT1",
                        "COLLISION_PROBABILITY = 1e-350\nOBJECT = OBJECT1"))
        first = self.run_view()
        self.rows.reverse()
        self.assertEqual(first, self.run_view())
        event = first["events"][0]
        self.assertTrue(event["revisions"][-1]["late"])
        self.assertEqual(event["revisions"][-1]["revision"], 5)
        self.assertEqual(event["latest"]["revision"], 6)
        self.assertEqual(event["latest"]["provider_pc"], "1e-350")
        self.assertEqual(event["latest"]["sha256"], hashlib.sha256(path.read_bytes()).hexdigest())

    ## @brief Verify optional digest pins against raw bytes before native execution.
    def test_digest(self):
        self.rows[0]["sha256"] = "0"*64
        with self.assertRaisesRegex(ValueError, "digest"):
            self.run_view()
        self.driver.assert_not_called()

    ## @brief Duplicate object names receive distinct labels without changing source identities.
    def test_labels(self):
        path = self.path.parent / self.rows[-1]["file"]
        path.write_text(path.read_text().replace("OBJECT_NAME = TEST-2", "OBJECT_NAME = TEST-1"))
        event = self.run_view()["events"][0]
        self.assertNotEqual(event["primary"], event["secondary"])
        self.assertIn("00002", event["secondary"])
        self.assertEqual(event["latest"]["objects"][1]["name"], "TEST-1")
        self.event["id"] = " TEST-1A "
        with self.assertRaises(ValueError):
            self.run_view()

    ## @brief Fleet ranking respects priority, exact deadlines, unresolved values and stable IDs.
    def test_order(self):
        rows = [dict(id=key, priority=priority, review_by=f"2024-02-28T{hour}:00:00Z",
                     latest=dict(pc=pc))
                for key, priority, hour, pc in (("F", "Review", 12, 0.), ("B", "Escalate", 15, .2),
                                               ("C", "Escalate", 15, .1), ("A", "Escalate", 15, .2),
                                               ("D", "Escalate", 15, None), ("E", "Escalate", 13, .1),
                                               ("G", "Overdue", 11, 0.))]
        self.assertEqual([r["id"] for r in sorted(rows, key=history.order)], list("GEDABCF"))

    ## @brief An exact cut escalates and an exact deadline takes precedence over a low point.
    def test_schedule(self):
        event = self.run_view()["events"][0]
        self.assertEqual(event["priority"], "Escalate")
        self.assertEqual(event["review_by"], "2024-02-28T20:00:00Z")
        self.assertEqual(event["review_h"], 8.)
        self.assertTrue(event["refresh_by_review"])
        self.event["review_by"] = "2024-02-28T17:14:59.999999999Z"
        self.assertFalse(self.run_view()["events"][0]["refresh_by_review"])
        self.event["review_by"] = event["expires"]
        self.assertTrue(self.run_view()["events"][0]["refresh_by_review"])
        self.event["review_by"] = event["review_by"]
        self.assertEqual(event["tca_h"], 12.)
        self.driver.return_value["pc"] = 0.
        self.assertEqual(self.run_view()["events"][0]["priority"], "Review")
        self.assertEqual(self.run_view(event["review_by"])["events"][0]["priority"], "Overdue")
        self.assertEqual(self.run_view("2024-02-28T17:15:00Z")["events"][0]["priority"], "Escalate")
        self.driver.return_value["pc"] = None
        self.assertEqual(self.run_view()["events"][0]["priority"], "Escalate")

    ## @brief Encounter history stays visible after TCA and sorts behind active reviews.
    def test_past(self):
        archive = json.loads((DEMO / "history.json").read_text())
        self.data["events"].append(archive["events"][1])
        before = self.run_view("2024-02-28T23:59:59.999999999Z")["events"]
        self.assertEqual(before[0]["priority"], "Overdue")
        self.assertEqual(before[0]["id"], "TEST-1A")
        for now in ("2024-02-29T00:00:00Z", "2024-02-29T00:00:00.000000001Z"):
            active, past = self.run_view(now)["events"]
            self.assertEqual(active["id"], "TEST-3A")
            self.assertEqual(past["priority"], "Past")
            self.assertEqual(past["id"], "TEST-1A")
            self.assertEqual(len(past["revisions"]), 6)
            self.assertIn("TCA", past["reasons"][0])

    ## @brief The 95 percent joint area includes both principal axes, even in a rotated basis.
    def test_ellipse(self):
        row = self.run_view()["events"][0]["latest"]
        self.assertAlmostEqual(row["sigma_major_m"], 3., places=14)
        self.assertAlmostEqual(row["sigma_minor_m"], 1., places=14)
        self.assertAlmostEqual(row["area95_m2"], 6 * math.pi * math.log(20.), places=12)
        for key in ("status", "selector_revision", "sigma_major_m", "sigma_minor_m", "area95_m2"):
            self.driver.return_value.pop(key)
        legacy = self.run_view()["events"][0]["latest"]
        self.assertTrue(legacy["review"])
        self.assertIsNone(legacy["sigma_major_m"])
        self.assertIsNone(legacy["sigma_minor_m"])
        self.assertIsNone(legacy["area95_m2"])
        self.driver.return_value["cov_m2"] = [[1., 2.], [2., 1.]]
        with self.assertRaises(ValueError):
            self.run_view()

    ## @brief Detect identity swaps, time drift, duplicate claims and path escapes.
    def test_association(self):
        path = self.path.parent / self.rows[-1]["file"]
        original = path.read_text()
        for changed in (original.replace("00001\n", "00003\n"),
                        original.replace("ORIGINATOR = CONJKIT", "ORIGINATOR = OTHER"),
                        original.replace("2024-02-29T00:00:00", "2024-02-29T00:01:01"),
                        original.replace("T11:15:00", "T11:30:00.000000001")):
            self.assertNotEqual(changed, original)
            path.write_text(changed)
            with self.assertRaises(ValueError):
                self.run_view()
        path.write_text(original)
        for update in (dict(revision=5), dict(file=self.rows[0]["file"]), dict(file="../other"),
                       dict(received="")):
            with self.subTest(update=update), self.assertRaises(ValueError):
                self.event["revisions"] = self.rows[:-1] + [dict(self.rows[-1], **update)]
                self.run_view()

    ## @brief Decline partial policies, invalid flags and physical time inversions.
    def test_policy(self):
        original = self.data
        for update in (dict(shared="false"), dict(cut=0.), dict(max_age_s=-1),
                       dict(tai_minus_utc=True), dict(unsupported={})):
            with self.subTest(update=update), self.assertRaises(ValueError):
                self.data = dict(original, **update)
                self.run_view()
        self.data = original
        for deadline in ("2024-02-29T00:00:00Z", "2024-02-29T01:00:00Z", "invalid"):
            self.event["review_by"] = deadline
            with self.subTest(deadline=deadline), self.assertRaises(ValueError):
                self.run_view()
        del self.event["review_by"]
        with self.assertRaises(ValueError):
            self.run_view()


## @brief Independent disk integration for each synthetic native probability.
class Native(unittest.TestCase):
    ## @brief Compare the complete archive to a 96-point Gaussian quadrature in radial position.
    @unittest.skipUnless(os.environ.get("CONJKIT_VIEW"), "set CONJKIT_VIEW to the built example")
    def test_all_revisions(self):
        queue = history.load(DEMO / "history.json", os.environ["CONJKIT_VIEW"])
        # All five latest CDMs have zero position–velocity cross blocks. Deadlines break ties.
        self.assertEqual([e["id"] for e in queue["events"]],
                         ["TEST-5A", "TEST-7A", "TEST-1A", "TEST-3A", "TEST-9A"])
        for event in queue["events"]:
            self.assertEqual(event["priority"], "Escalate")
            self.assertIn("covariance", event["latest"]["issues"])
        self.assertEqual([e["id"] for e in queue["events"] if "Pc at or above cut" in e["reasons"]],
                         ["TEST-1A", "TEST-3A"])
        nodes, weights = np.polynomial.legendre.leggauss(96)
        rows = [row for event in queue["events"] for row in event["revisions"]]
        self.assertEqual(len(rows), 16)
        for row in rows:
            raw = (DEMO / "cdms" / (row["message_id"] + ".cdm")).read_text().splitlines()
            values = lambda key: [float(s.split()[2]) for s in raw if s.startswith(key + " =")]
            miss = abs(values("X")[0] - values("X")[1])
            width = math.sqrt(sum(values("CR_R")))
            height = math.sqrt(sum(values("CN_N")))
            self.assertEqual(row["method"], "2D disk")
            self.assertAlmostEqual(row["sigma_major_m"], height, places=12)
            self.assertAlmostEqual(row["sigma_minor_m"], width, places=12)
            radius = row["radius_m"]
            terms = []
            for node, weight in zip(nodes, weights):
                angle = node * math.pi / 2
                y = radius * math.cos(angle)
                z = (radius * math.sin(angle) - miss) / width
                terms.append(weight * y * math.exp(-z*z/2) * math.erf(y / (math.sqrt(2)*height)))
            pc = math.fsum(terms) * math.pi / (2 * math.sqrt(2*math.pi) * width)
            self.assertTrue(math.isclose(pc, row["pc"], rel_tol=1e-12), row["message_id"])
