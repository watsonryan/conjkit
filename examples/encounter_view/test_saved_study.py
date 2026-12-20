## @file test_saved_study.py
# @brief Exercise offline rendering on native plane, transfer and missing-covariance studies.
# @author Watson
from copy import deepcopy
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import saved_study


## @brief Verify physical associations independently of captured files.
class VisitSupport(unittest.TestCase):
    ## @brief A missing velocity block must identify an affected object and cannot carry a count.
    def test_position_covariance(self):
        segment = dict(begin_ns="0", end_ns="1", status_code=15, count=None,
                       covariance_mismatch=[False, True])
        row = dict(status="missing_velocity_covariance", quantity="expected_inward_entries",
                   begin_ns="0", end_ns="1", missing=1, intervals=1, transitions=[],
                   segments=[segment], value=None)
        saved_study.verify_intervals(row)
        for bad in (dict(count=0.), dict(covariance_mismatch=[False, False]),
                    dict(covariance_mismatch=[1, 0]), dict(covariance_mismatch=None)):
            with self.assertRaises(ValueError):
                saved_study.verify_intervals(dict(row, segments=[dict(segment, **bad)]))

    ## @brief Reject potential-only overlap, missing confirmation and malformed inner support.
    def test_overlap(self):
        visit = dict(confirmed=True, begin_ns="1", end_ns="6", minimum_lo_ns=None,
                     minimum_hi_ns=None, inside_lo_ns="2", inside_hi_ns="4")
        before = dict(primary="A", secondary="B", scenario="coast", parent="", begin_ns="0",
                      end_ns="11", visits=[visit], associated=False, introduced=0, removed=0,
                      status="computed")
        after = dict(before, scenario="burn", parent="coast", associated=True,
                     visits=[dict(visit, begin_ns="5", end_ns="10", inside_lo_ns="6", inside_hi_ns="9")])
        rows = [before, after]
        with self.assertRaises(ValueError):
            saved_study.verify_visits(rows)
        after["associated"] = False
        saved_study.verify_visits(rows)
        visit["inside_hi_ns"] = "6"
        after["associated"] = True
        saved_study.verify_visits(rows)
        for bad in (dict(inside_lo_ns="0"), dict(inside_hi_ns="7"), dict(confirmed=False),
                    dict(inside_lo_ns=None), dict(inside_hi_ns="1")):
            with self.subTest(change=bad), self.assertRaises(ValueError):
                saved_study.verify_visits([dict(before, visits=[dict(visit, **bad)]), after])
        for row in rows:  # A pre-support archive can still be inspected with its original semantics.
            del row["visits"][0]["inside_lo_ns"], row["visits"][0]["inside_hi_ns"]
        saved_study.verify_visits(rows)
        before["visits"][0]["confirmed"] = False
        with self.assertRaises(ValueError):
            saved_study.verify_visits(rows)


## @brief Consume immutable study directories produced before starting the test process.
@unittest.skipUnless(os.getenv("CONJKIT_SAVED_STUDIES"), "set CONJKIT_SAVED_STUDIES to the three recorded studies")
class Offline(unittest.TestCase):
    ## @brief Isolate each writable archive from both the source and other subcases.
    # @param name Name of one of the original studies.
    # @return A fresh copy removed at the end of the test.
    def copy_study(self, name):
        private = tempfile.TemporaryDirectory()
        self.addCleanup(private.cleanup)
        return shutil.copytree(Path(os.environ["CONJKIT_SAVED_STUDIES"])/name, Path(private.name)/name)

    ## @brief Read a fresh copy of one authenticated study for in-memory changes.
    # @param name Original saved study.
    # @return Decoded study.
    def load(self, name="transfer"):
        source = self.copy_study(name)
        return saved_study.load(source, self.fingerprint(source)["checksums.json"])

    ## @brief Record exact bytes before and after each offline rendering pass.
    # @param path Saved study directory.
    # @return Payload hashes by name including the checksum manifest.
    @staticmethod
    def fingerprint(path):
        return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in path.iterdir()}

    ## @brief Render every scientific row and visit without an executable or a new calculation.
    def test_offline(self):
        with patch("subprocess.run", side_effect=AssertionError("attempted solver")):
            for name in ("plane", "transfer", "partial"):
                source = self.copy_study(name)
                before = self.fingerprint(source)
                dest = source.parent/(name+"-figures")
                saved_study.render(source, dest, before["checksums.json"])
                self.assertEqual(before, self.fingerprint(source))
                page = (dest/"study.html").read_text()
                self.assertTrue((dest/"study.pdf").read_bytes().startswith(b"%PDF"))
                self.assertIn("data:image/", page)
                self.assertNotIn("<script", page)
                self.assertNotIn("https://", page)
                rows = [json.loads(line) for line in (source/"results.jsonl").read_bytes().splitlines()]
                self.assertEqual(len(rows), 3 if name == "plane" else 7)
                for row in rows:
                    self.assertIn(row["key"], page)
                    if row["value"] is not None:
                        self.assertIn(str(row["value"]), page)
                if name != "plane":
                    for label in ("TAI", "Archive input validity", "A / C", "burn_A", "no_overlap_enclosure",
                                  "Disagreement", "1735689637004000000", "1 introduced", "2 removed"):
                        self.assertIn(label, page)
                    clocks = json.loads((source/"manifest.json").read_bytes())["resolved"]["archive_clocks"]
                    for clock in clocks:
                        self.assertIn(clock["path"], page)
                    original = json.loads((source/"assessment.json").read_bytes())
                    self.assertIn(original["policy_sha256"], page)
                if name == "partial":
                    for label in ("missing_covariance", "Incomplete", "Unavailable"):
                        self.assertIn(label, page)
                with self.assertRaises(ValueError):
                    saved_study.render(source, dest, before["checksums.json"])

    ## @brief Enforce trust and fail before any output is published.
    def test_seal(self):
        path = self.copy_study("transfer")
        dest = path.parent/"report"
        sha = self.fingerprint(path)["checksums.json"]
        with self.assertRaises(ValueError):
            saved_study.render(path, dest, "0"*64)
        with self.assertRaises(ValueError):
            saved_study.render(path, path/"plot", sha)
        target = path/"results.jsonl"
        target.write_bytes(target.read_bytes()+b" ")
        with self.assertRaises(ValueError):
            saved_study.render(path, dest, sha)
        self.assertFalse(dest.exists())

    ## @brief Reject impossible inventory, duty and support summaries after superficial resealing.
    def test_roster(self):
        for name, field, change in [("inventory", "keys", lambda keys: keys[:-1]),
                                    ("coverage", "attempts", lambda n: n-1),
                                    ("coverage", "complete", lambda status: not status),
                                    ("coverage", "geometry", lambda rows: rows[:-1]),
                                    ("assessment", "clearance", lambda _: True)]:
            with self.subTest(name=name, field=field):
                source = self.copy_study("partial")
                payload = source/(name+".json")
                data = json.loads(payload.read_bytes())
                data[field] = change(data[field])
                payload.write_text(json.dumps(data))
                seal = self.reseal(source)
                with self.assertRaises(ValueError):
                    saved_study.load(source, seal)

    ## @brief Recompute all superficial payload hashes as an adversarial producer would.
    # @param source Isolated writable copy of a completed run.
    # @return Digest of the newly written checksums file.
    def reseal(self, source):
        sums = self.fingerprint(source)
        del sums["checksums.json"]
        seal = json.dumps(sums).encode()
        (source/"checksums.json").write_bytes(seal)
        return hashlib.sha256(seal).hexdigest()

    ## @brief Reject logical mutations even when the outer seal and scientific hashes agree.
    def test_inconsistent_row(self):
        for field, value in [("domain", "full_window"), ("stage", "adopted"), ("status", "unknown"),
                             ("adopted", True), ("value", 1.1), ("evidence", "estimated_count")]:
            with self.subTest(field=field):
                source = self.copy_study("plane")
                records = source/"results.jsonl"
                lines = records.read_text().splitlines()
                first = json.loads(lines[0])
                first[field] = value
                lines[0] = json.dumps(first, separators=(",", ":"))
                records.write_text("\n".join(lines)+"\n")
                keyed = {json.loads(line)["key"]: line for line in lines}
                canonical = "{"+",".join(json.dumps(key)+":"+keyed[key] for key in sorted(keyed))+"}"
                manifest = source/"manifest.json"
                model = json.loads(manifest.read_bytes())
                manifest.write_text(manifest.read_text().replace(model["scientific_sha256"],
                                    hashlib.sha256(canonical.encode()).hexdigest()))
                seal = self.reseal(source)
                with self.assertRaises(ValueError):
                    saved_study.load(source, seal)

    ## @brief Reject changed policy bytes, unsupported conclusions, missing comparisons and stale clocks.
    def test_policy(self):
        source = self.copy_study("transfer")
        path = source/"assessment.json"
        data = json.loads(path.read_bytes())
        model = json.loads((source/"manifest.json").read_bytes())["resolved"]
        rows = data["comparisons"]
        first = rows[0]
        for mode, target, change in (
                ("policy", data, dict(policy_text=data["policy_text"]+" ")),
                ("hash", data, dict(policy_sha256="0"*64)),
                ("expiry", data, dict(as_of_ns=model["products"][0]["expires_ns"])),
                ("erase", data, dict(comparisons=rows[:-1])),
                ("whole_cut", data, dict(comparisons=[r for r in rows if r["cut"] != first["cut"]])),
                ("cut", first, dict(cut=.75)),
                ("point", first, dict(point_at_or_above=not first["point_at_or_above"])),
                ("planning", first, dict(planning="no")),
                ("post", first, dict(post="no")),
                ("review", first, dict(review=not first["review"])),
                ("disagreement", first, dict(disagreement=not first["disagreement"])),
                ("reason", first, dict(reason="cleared"))):
            with self.subTest(mode=mode), patch.dict(target, change):
                path.write_text(json.dumps(data))
                seal = self.reseal(source)
                with self.assertRaises(ValueError):
                    saved_study.load(source, seal)

    ## @brief Disk estimates conditioned on different variance floors cannot disagree.
    def test_variance_floor(self):
        run = self.load()
        model = run["manifest"]["resolved"]
        model["comparison_scope"] = "variance_floor"
        original = next(r for r in run["rows"] if r["quantity"] == "plane_pc")
        options = {"minimum_variance_m2": 100000.0}
        model["requests"].append(dict(method="conjkit.pc.elrod", options=options))
        row = dict(original, key="floored", method="conjkit.pc.elrod", value=5e-6,
                   ordinal=len(model["requests"])-1)
        run["rows"].append(row)
        decisions = run["assessment"]["comparisons"]
        decisions.extend([dict(d, key="floored", point_at_or_above=row["value"] >= d["cut"])
                          for d in decisions if d["key"] == original["key"]])
        saved_study.verify_policy(run)
        # Identical floors or a legacy policy require an explicit disagreement.
        for floor in (0., 100000.):
            options["minimum_variance_m2"] = floor
            if floor:
                del model["comparison_scope"]
            with self.assertRaises(ValueError):
                saved_study.verify_policy(run)

    ## @brief A reference denial is one non-numeric obligation per full window even without visits.
    def test_reference_denials(self):
        run = self.load()
        manifest = run["manifest"]
        config = manifest["configuration_sha256"]
        ordinal = manifest["request_count"]
        reference = dict(method="Pc2D_Foster", revision="4d1d54e69f8c425084c6b9dba0ff76ed9201badd",
                         required=False)
        manifest["resolved"]["requests"].append(reference)
        manifest["request_count"] += 1
        assessment = run["assessment"]
        cuts = json.loads(assessment["policy_text"])["cuts"]
        denials = []
        for duty in manifest["resolved"]["duties"]:
            key = [duty["scenario"], duty["primary"], duty["secondary"], ordinal, None, "unavailable"]
            identity = [config, json.dumps(key, separators=(",", ":")), reference["method"],
                        reference["revision"], "campaign", duty["pair_digest"]]
            current = "key_revision" in manifest["resolved"]
            if current:
                identity.extend(["comparison", None])
            encoded = json.dumps(identity, separators=(",", ":")).encode()
            row_id = hashlib.sha256(encoded).hexdigest()
            denials.append(dict(duty, **reference, key=row_id, ordinal=ordinal, visit=None, value=None,
                                stage="comparison", clearance=False, adopted=False, units="dimensionless",
                                domain="full_window", quantity="unavailable", status="reference_only",
                                evidence="unavailable", intervals=0, missing=0))
            if current:
                denials[-1]["visit_scope"] = None
            run["inventory"]["keys"].append(row_id)
            run["inventory"]["attempts"] += 1
            run["coverage"]["attempts"] += 1
            for cut in cuts:
                assessment["comparisons"].append(dict(key=row_id, cut=cut, planning="unknown", post="unknown",
                    review=True, disagreement=False, reason="no_overlap_enclosure", point_at_or_above=None))
        self.assertEqual(len(denials), 4)
        run["rows"].extend(denials)
        saved_study.reconcile(run)
        self.assertIn("reference_only", saved_study.page(run, []))
        for field, value in (("domain", "qualified_local_minimum"), ("value", 0.), ("units", "entries"),
                             ("quantity", "plane_pc"), ("evidence", "diagnostic_point"), ("required", True)):
            with self.subTest(field=field), patch.dict(denials[-1], {field: value}), self.assertRaises(ValueError):
                saved_study.reconcile(run)

    ## @brief A resealed inventory cannot manufacture support by changing timestamps or totals.
    def test_time_domains(self):
        run = self.load()
        total = next(r for r in run["rows"] if r.get("segments"))
        segments = total["segments"]
        first = segments[0]
        pairs = run["coverage"]["geometry"]
        visit = pairs[0]["visits"][0]
        transition = dict(epoch_ns=total["begin_ns"], object="1", status_code=9)
        for mode, target, change in (
                ("gap", first, dict(end_ns=str(int(first["end_ns"])-1))),
                ("aggregate", total, dict(value=total["value"]+.01)),
                ("status", first, dict(status_code=6)),
                ("missing", total, dict(missing=total["missing"]+1)),
                ("count", first, dict(count=None)),
                ("support", total, dict(segments=segments[:-1])),
                ("transition", total, dict(transitions=[*total["transitions"], transition])),
                ("window", visit, dict(begin_ns=str(int(pairs[0]["begin_ns"])-1))),
                ("minimum", visit, dict(minimum_hi_ns=str(int(visit["minimum_lo_ns"])-1))),
                ("introduced", pairs[-1], dict(introduced=0)),
                ("removed", pairs[-2], dict(removed=0)),
                ("associated", pairs[-1], dict(associated=False))):
            with self.subTest(mode=mode), patch.dict(target, change), self.assertRaises(ValueError):
                saved_study.reconcile(run)

    ## @brief Check the full clock roster even when the numerical products remain valid.
    def test_archive_roster(self):
        run = self.load()
        manifest = run["manifest"]
        model = manifest["resolved"]
        roster = model["archive_clocks"]
        self.assertEqual(sorted(c["kind"] for c in roster), ["catalog", "maneuver", "offsets"]+["product"]*4)
        origin = next(c for c in roster if c["kind"] == "catalog")
        offsets = next(c for c in roster if c["kind"] == "offsets")
        inputs = manifest["inputs"]
        for mode, target, change in (
                ("drop", model, dict(archive_clocks=[c for c in roster if c is not origin])),
                ("duplicate", model, dict(archive_clocks=roster+[origin])),
                ("substitute", origin, dict(source="1"*64)),
                ("orphan", inputs, {"unexpected.json": "2"*64}),
                ("role", model, dict(offset_source=origin["source"])),
                ("product", model["products"][0], dict(received_ns=model["cutoff_ns"])),
                ("history", model["scenarios"][-1], dict(history="3"*64)),
                ("policy", manifest, dict(policy_sha256="4"*64)),
                ("creation", origin, dict(created_ns=str(int(origin["received_ns"])+1))),
                ("float", origin, dict(received_ns=float(origin["received_ns"]))),
                ("extra", origin, dict(other=origin["path"]))):
            with self.subTest(mode=mode), patch.dict(target, change), self.assertRaises(ValueError):
                saved_study.reconcile(run)
        for mode, target, key in (("absent", model, "archive_clocks"), ("pin", inputs, origin["path"])):
            with self.subTest(mode=mode), patch.dict(target):
                del target[key]
                with self.assertRaises(ValueError):
                    saved_study.reconcile(run)
        with self.subTest(mode="swap"), patch.dict(origin, kind="offsets"), patch.dict(offsets, kind="catalog"):
            with self.assertRaises(ValueError):
                saved_study.reconcile(run)
        with self.subTest(mode="cutoff"), patch.dict(origin, expires_ns=model["cutoff_ns"]), \
                patch.dict(run["assessment"], as_of_ns=origin["received_ns"]), self.assertRaises(ValueError):
            saved_study.reconcile(run)
        changed = self.load("plane")
        changed["manifest"]["resolved"]["archive_clocks"] = []
        with self.assertRaises(ValueError):
            saved_study.reconcile(changed)

    ## @brief Each auxiliary receipt is inclusive and each expiry exclusive to the nanosecond.
    def test_auxiliary_clocks(self):
        original = self.load()
        for kind in ("catalog", "offsets", "maneuver", "product"):
            run = deepcopy(original)
            model = run["manifest"]["resolved"]
            row = next(c for c in model["archive_clocks"] if c["kind"] == kind)
            cutoff = int(model["cutoff_ns"])
            row.update(received_ns=str(cutoff-2), expires_ns=str(cutoff+2))
            if kind == "product":
                for product in model["products"]:
                    if product["source"] == row["source"]:
                        product.update(received_ns=row["received_ns"], expires_ns=row["expires_ns"])
            for delta in (-3, -2, -1, 1, 2, 3):
                with self.subTest(kind=kind, delta=delta):
                    run["assessment"]["as_of_ns"] = str(cutoff+delta)
                    if -2 <= delta < 2:
                        saved_study.reconcile(run)
                    else:
                        with self.assertRaises(ValueError):
                            saved_study.reconcile(run)

    ## @brief Multiple paths for a reused product must report identical source clocks.
    def test_shared_product_clocks(self):
        run = self.load()
        manifest = run["manifest"]
        model = manifest["resolved"]
        # No original policy means no remaining pin, even after a diagnostic reassessment.
        digest = manifest["policy_sha256"]
        del manifest["inputs"][next(k for k, v in manifest["inputs"].items() if v == digest)]
        manifest["policy_sha256"] = None
        saved_study.verify_policy(run)
        product = model["products"][1]
        clock = next(c for c in model["archive_clocks"] if c["source"] == product["source"])
        alias = dict(clock, path="inputs/reused.product.json")
        manifest["inputs"][alias["path"]] = alias["source"]
        model["archive_clocks"].append(alias)
        with self.assertRaises(ValueError):
            saved_study.verify_policy(run)
        model["products"].append(dict(product, scenario="burn_A"))
        saved_study.verify_policy(run)
        alias["expires_ns"] = str(int(alias["expires_ns"])-1)
        with self.assertRaises(ValueError):
            saved_study.verify_policy(run)
