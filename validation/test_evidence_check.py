## @file test_evidence_check.py
# @brief Exercise Appendix A integrity failures using synthetic records and optional real runs.
# @author Watson
"""Unit checks need no private files. Use --archive ROOT PHASE MANIFEST SHA256
to exercise additional in-memory mutations against a verified full archive.
"""
import json
from pathlib import Path
import sys
import unittest
from xml.etree import ElementTree as ET

if __package__:
    from . import evidence_check as audit
else:
    import evidence_check as audit


## @brief Offline integrity tests with a positive control before every corruption.
class Integrity(unittest.TestCase):
    ## @brief The manifest itself requires a trusted digest and binds the phase.
    def test_digest(self):
        files = {"key": b"a"}
        manifest = audit.canonical(audit.manifest(files, "baseline", ["test"]))
        pin = audit.digest(manifest)
        self.assertEqual(audit.authenticate(files, "baseline", manifest, pin), ["test"])
        for change in (({"key": b"b"}, "baseline", manifest),
                       (files, "candidate", manifest), (files, "baseline", manifest+b" ")):
            with self.assertRaises(ValueError):
                audit.authenticate(*change, pin)

    ## @brief A unique worksheet identity and exact inventory are both required.
    def test_inventory(self):
        a, b = dict(row=1, key="A"), dict(row=2, key="B")
        self.assertEqual(audit.ordered([b, a], [1, 2]), [a, b])
        for bad in ([b], [a, a], [a, dict(b, key="A")], [a, dict(b, row=3)]):
            with self.assertRaises(ValueError):
                audit.ordered(bad, [1, 2])

    ## @brief Do not let the JSON decoder erase unsupported data.
    def test_malformed(self):
        for data in (b'{"x":1,"x":2}', b'{"x":1e1000}', b'[NaN]', b'[Infinity]', b'[1e-9999]'):
            with self.assertRaises(ValueError):
                audit.decode(data)

    ## @brief Check an inclusive cut exactly at the reference and a forced-only violation.
    def test_scope(self):
        flags = dict(route=True, review=True, selected=True)
        for stage in audit.RUNS[:3]:
            flags.update({stage: True, stage+"_violation": True, stage+"_bits": True})
        actual = dict(method=10, review=False, adopted=.1, stages=[.1, 1e-7, .3],
                      raw_nc=[1e-7, .3], flags=[0, 0, 0])
        row = dict(reference=dict(stages=[.1, 1e-7, .3], flags=[0, 0, 0]),
                   actual=actual, row=2, passed=flags)
        self.assertEqual(audit.score(row, False)[2], [])
        actual["stages"][1] = actual["raw_nc"][0] = 9.9e-8
        with self.assertRaises(ValueError):
            audit.score(row, False)
        flags["reduced"] = False
        self.assertEqual(audit.score(row, False)[2], [("reduced", 2, 1e-7)])
        actual["flags"][1] = 1
        with self.assertRaises(ValueError):
            audit.score(row, False)

    ## @brief Changed cut headers, missing records and changed threshold flags fail independently.
    def test_cuts(self):
        csv = (b"workbook_row,run,reference,native,native_method_tenths,review_if_selected,"
               b"relative_error,within_stage_tolerance,flip_at_1e-08,flip_at_1e-07,"
               b"flip_at_1e-06,flip_at_1e-04\n2,plane,0.1,0.1,,,0.0,1,0,0,0,0\n")
        expected = [(2, "plane", .1, .1, "", "", 0., 1, 0, 0, 0, 0)]
        audit.thresholds(csv, expected)
        for data in (csv.replace(b"1e-04", b"1e-03"), csv[:-2]+b"1\n", csv.splitlines()[0]):
            with self.assertRaises(ValueError):
                audit.thresholds(data, expected)

    ## @brief Detect missing and skipped CTest and Python checks independently of summary totals.
    def test_missing_test(self):
        suite = (b'<testsuite tests="1" failures="0"><testcase name="x" status="run">'
                 b'<system-out>ok</system-out></testcase></testsuite>')
        self.assertEqual(audit.suite(suite, ["x"]), {"x": "ok"})
        with self.assertRaises(ValueError):
            audit.suite(suite, ["x", "y"])
        with self.assertRaises(ValueError):
            audit.suite(suite.replace(b"<system-out>", b"<skipped/><system-out>"), ["x"])
        text = "test_x (module.Check) ... ok\nRan 1 test in 1s\nOK\n"
        self.assertEqual(audit.python_results(text, ["module.Check.test_x"]), [])
        with self.assertRaises(ValueError):
            audit.python_results(text.replace("ok", "skipped 'dependency'"), ["module.Check.test_x"])

    ## @brief Detect internally inconsistent Decimal pass counts and method vectors.
    def test_planes(self):
        row = dict(row=2, key="k", actual=["0.1"]*8, reference=["0.1"]*8, relative=["0"]*8)
        report = dict(methods=list(audit.METHODS), tolerance=1e-12, total=1, rows=[row],
                      summary={k: dict(passed=1, worst="0") for k in audit.METHODS})
        self.assertEqual(audit.planes(report, [2]), [row])
        for key in ("reference", "actual", "relative"):
            old = row[key][2]
            row[key][2] = "0.2"
            with self.assertRaises(ValueError):
                audit.planes(report, [2])
            row[key][2] = old
        report["tolerance"] = 1e-4
        with self.assertRaises(ValueError):
            audit.planes(report, [2])

    ## @brief A zero-hit trial must preserve review without adopting the inadequate fraction.
    def test_one_trial(self):
        before = "plane=0.1 adopted=50 pc=0 upper95=0.95 review=0"
        after = "plane=0.1 adopted=30 pc=0.11 upper95=0.95 review=1"
        audit.one_trial(before, True)
        audit.one_trial(after, False)
        for changed in (before, after[:-1]+"0", after.replace("0.95", "0.9"),
                        after.replace("adopted=30", "adopted=50")):
            with self.assertRaises(ValueError):
                audit.one_trial(changed, False)

    ## @brief All pair slabs, retry evidence and independent labels must be accounted for.
    def test_stress(self):
        text = ("objects=4096 pair_slabs=8386560 matched=2048 missed=0 extra=0 "
                "injected_omissions=1 unresolved=0 faults=0 gaps=0 rejected_pairs=131072 "
                "pruned=8384512 tested=2048 outside=8384512 retained=2048 recall=1.000")
        audit.stress(text)
        for token in ("pruned=8384512", "tested=2048", "injected_omissions=1", "rejected_pairs=131072"):
            with self.assertRaises(ValueError):
                audit.stress(text.replace(token, token.split("=")[0]+"=0"))


## @brief Run deliberate single faults on verified original reports, without writing the archive.
# @param root Directory holding Appendix A outputs.
# @param phase Explicit baseline or candidate run.
# @param manifest Saved inventory path.
# @param pin Independently maintained trusted inventory digest.
def exercise(root, phase, manifest, pin):
    files = audit.read_run(Path(root))
    data = Path(manifest).read_bytes()
    tests = audit.authenticate(files, phase, data, pin)
    original = audit.inspect(files, phase, tests)
    print("Control", json.dumps(original, sort_keys=True))
    stale = dict(files)
    stale["stress.log"] += b" "
    try:
        audit.authenticate(stale, phase, data, pin)
    except ValueError as exc:
        print("Rejected stale digest", exc)
    else:
        raise AssertionError("stale digest accepted")
    cases = {}
    for name, mutate in (
            ("missing row", lambda doc: doc["rows"].pop()),
            ("duplicate row", lambda doc: doc["rows"].__setitem__(2, doc["rows"][1])),
            ("changed tolerance", lambda doc: doc["tolerances"].__setitem__(0, 1e-5)),
            ("changed oracle", lambda doc: doc["rows"][0]["reference"]["stages"].reverse()),
            ("changed flag", lambda doc: doc["rows"][0]["actual"]["flags"].__setitem__(0, 1)),
            ("false agreement", lambda doc: doc["summary"].__setitem__("plane", 53))):
        item = audit.decode(files["orbital.json"])
        mutate(item)
        cases[name] = ("orbital.json", audit.canonical(item))
    cases["changed cut"] = ("thresholds.csv", files["thresholds.csv"].replace(b"flip_at_1e-07",
                                                                            b"flip_at_1e-05"))
    cases["malformed probability"] = ("orbital.json", b'{"x":NaN}')
    cases["hidden discrepancy"] = ("orbital.exit", b"0" if files["orbital.exit"].strip() == b"1" else b"1")
    cases["unaccounted pair"] = ("stress.log", files["stress.log"].replace(b"matched=2048", b"matched=2047"))
    cases["stale nested digest"] = ("strict.json", files["strict.json"].replace(b"report_sha256", b"invalid"))
    for name in ("missing test", "skipped probe"):
        path = "host/ctest.xml" if name == "missing test" else "proposed.xml"
        xml = ET.fromstring(files[path])
        test = xml.find("testcase")
        if name == "missing test":
            xml.remove(test)
            xml.set("tests", str(len(xml.findall("testcase"))))
        else:
            ET.SubElement(test, "skipped")
        cases[name] = (path, ET.tostring(xml))
    for name, (key, value) in cases.items():
        if value == files[key]:
            raise AssertionError("mutation did not change bytes " + name)
        # Bypass the outer digest deliberately. The semantics must still fail.
        try:
            audit.inspect({**files, key: value}, phase, tests)
        except (ValueError, KeyError) as exc:
            print("Rejected", name, exc)
        else:
            raise AssertionError("semantic mutation accepted " + name)
    if original != audit.inspect(files, phase, tests):
        raise AssertionError("input archive changed")
    print("Restored control verified", len(cases)+1, "mutations rejected")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--archive"]:
        exercise(*sys.argv[2:])
    else:
        unittest.main()
