## @file test_octave_study.py
# @brief Verify observed-only decision totals for the no-cost reference workflow.
# @author Watson
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest import mock

if __package__:
    from . import octave_study, orbital
else:
    import octave_study
    import orbital


## @brief Exercise inclusive threshold comparisons and missing external diagnostics.
class OctaveStudy(unittest.TestCase):
    ## @brief A missing plane runtime must leave a measurable full comparison in the report.
    def test_fresh_profiles(self):
        with tempfile.TemporaryDirectory() as root, contextlib.redirect_stdout(io.StringIO()), \
                mock.patch.object(octave_study.capture, "capture") as launch, \
                mock.patch.object(octave_study.compare, "native") as compare:
            launch.side_effect = [octave_study.compare.ReferenceUnavailable("missing runtime"), {}]
            compare.return_value = dict(status="fail", runtime=dict(status="pass"), count=53)
            status = octave_study.main(["--handoff", "bundle", "--cara", "sdk", "--driver", "driver",
                                       "--output", root, "--datatypes", "dates.tgz"])
            self.assertEqual(status, 3)
            requests = [args[0] for args, _ in launch.call_args_list]
            self.assertEqual([(r.engine, r.mode, r.octave_datatypes) for r in requests],
                             [("octave", "plane", None), ("octave", "full", Path("dates.tgz"))])
            report = json.loads(next(Path(root).glob("octave-*/summary.json")).read_bytes())
            self.assertEqual(report["checks"]["plane"]["status"], "reference_unavailable")
            self.assertEqual(report["checks"]["full"]["status"], "fail")

    ## @brief Reuse both original directories without launching an engine or hiding a failure.
    def test_saved_profiles(self):
        with tempfile.TemporaryDirectory() as root, contextlib.redirect_stdout(io.StringIO()), \
                mock.patch.object(octave_study.capture, "capture") as launch, \
                mock.patch.object(octave_study.compare, "native") as compare:
            compare.side_effect = [dict(status=s, runtime=dict(status="pass"), count=53)
                                   for s in ("fail", "pass")]
            status = octave_study.main(["--handoff", "bundle", "--cara", "sdk", "--driver", "driver",
                                       "--output", root, "--captures", "saved"])
            self.assertEqual(status, 1)
            launch.assert_not_called()
            self.assertEqual([args[0].reference for args, _ in compare.call_args_list],
                             [Path("saved/plane"), Path("saved/full")])
            report = json.loads(next(Path(root).glob("octave-*/summary.json")).read_bytes())
            self.assertTrue(report["diagnostic_only"])
            self.assertEqual(report["status"], "fail")

    ## @brief A failed call and a missing selection cannot add successful observations.
    def test_selection(self):
        same = orbital.measure(1.e-8, 1.e-8, 1.e-12)
        different = orbital.measure(0., 1.e-8, 1.e-12)
        absent = orbital.measure(None, None, 1.e-12)
        rows = [dict(adopted=same, checks={"code": True}),
                dict(adopted=different, checks={"code": False}),
                dict(adopted=absent, checks={"code": None}),
                dict(status="driver_failed")]
        result = octave_study.selection(rows)
        self.assertEqual(result["code"], {"matched": 1, "compared": 2})
        self.assertEqual(result["value"], {"matched": 1, "compared": 2})
        self.assertEqual(result["thresholds"], {"matched": 7, "compared": 8})

    ## @brief The forced file wrapper exposes stage values without an adopted probability.
    def test_unavailable(self):
        self.assertEqual(octave_study.selection([dict(adopted=None, checks={})])["thresholds"],
                         {"matched": 0, "compared": 0})

    ## @brief Preserve each reached stage's denominator and distinguish raw counts from caps.
    def test_stages(self):
        calls = [dict(stages=[dict(name="plane", pc={"within": True}),
                              dict(name="reduced", nc={"within": False}, capped={"within": True}),
                              dict(name="integrated", nc={"within": None})]),
                 dict(stages=[dict(name="plane", pc={"within": False}),
                              dict(name="reduced"), dict(name="integrated")]),
                 dict(status="driver_failed")]
        self.assertEqual(octave_study.stages(calls), {
            "plane": {"matched": 1, "compared": 2},
            "reduced": {"matched": 0, "compared": 1},
            "integrated": {"matched": 0, "compared": 0}})
