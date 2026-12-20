## @file test_native_trace.py
# @brief Challenge normalized call and method comparisons with independently changed observations.
# @author Watson
"""No external runtime or archived results required."""

import copy
import math
import struct
import unittest

if __package__:
    from . import native_trace as traces, orbital
else:
    import native_trace as traces
    import orbital


## @brief Generate a three-stage, fully observed automatic selector call.
# @return Synthetic call following the normalized engine comparison schema.
def automatic():
    stages = [dict(name=name, attempted=True, success=True, reason=None, code=code, flags=flags,
                   nc=mass if i else None, capped=mass, pc=mass,
                   interpretation="single_entry" if i else "disk")
              for i, (name, code, flags, mass) in enumerate(zip(
                  traces.STAGES, (10, 25, 35), (111, 11, 0), (1e-11, 1e-6, .003)))]
    return dict(name="crossOff", status="returned", density=False, stages=stages,
                requested=list(traces.STAGES), attempted=list(traces.STAGES),
                code=35, pc=.003, review=False)


## @brief Decode one synthetic analytic engine call with exact binary64 and logical fields.
# @param fields Scalar results and diagnostics produced by the selector or three-output wrapper.
# @param name Captured mode.
# @return Normalized engine call.
def engine(fields, name="crossOff"):
    rows = {(name, key, "1", "1"): (("logical", str(int(x))) if type(x) is bool else
                                    ("double", struct.pack(">d", x).hex()))
            for key, x in fields.items()}
    return traces.engine_call(rows, name, "returned")


## @brief Tests for independent evidence, missing fields and invalid data.
class Normalized(unittest.TestCase):
    ## @brief Require exact submethods even where a family or all numerical answers match.
    def test_mutations(self):
        actual = automatic()
        self.assertEqual(traces.compare_call(actual, actual)["status"], "pass")
        for key, value in (("flags", 10), ("code", 26), ("nc", .001), ("capped", .001)):
            ref = copy.deepcopy(actual)
            ref["stages"][1][key] = value
            result = traces.compare_call(actual, ref)
            self.assertEqual(result["status"], "fail", key)
        for key, value in (("attempted", list(reversed(traces.STAGES))), ("pc", .002),
                           ("code", 30), ("review", True)):
            ref = dict(actual, **{key: value})
            self.assertEqual(traces.compare_call(actual, ref)["status"], "fail", key)
        ref = copy.deepcopy(actual)
        ref["stages"][1]["code"] = None
        self.assertEqual(traces.compare_call(actual, ref)["status"], "unknown")
        for stages in ([], actual["stages"][::-1], [actual["stages"][0]]*3):
            with self.assertRaises(ValueError):
                traces.compare_call(actual, dict(actual, stages=stages))

    ## @brief Forced wrapper exposes stage quantities only, independently of automatic adoption.
    def test_forced(self):
        fields = dict(Pc2D=1.e-11, Nc2D=1.e-6, Nc3D=.003)
        ref = engine(fields, "forcedThree")
        self.assertIsNone(ref["code"])
        self.assertIsNone(ref["review"])
        self.assertIsNone(ref["stages"][1]["code"])
        self.assertIsNone(ref["stages"][2]["flags"])
        actual = dict(automatic(), name="forcedThree")
        result = traces.compare_call(actual, ref)
        self.assertEqual(result["status"], "unknown")
        self.assertTrue(result["stages"][1]["nc"]["within"])
        with self.assertRaises(ValueError):
            engine(dict(fields, Nc2D=math.nan), "forcedThree")

    ## @brief Preserve each selected Hall estimate before the external cap at one.
    def test_hall_raw_counts(self):
        fields = {"Pc": 1., "out.PcMethodNum": 3.5, "out.PcMethodMax": 3.5,
                  "out.Pc2D": 1.e-11, "out.Nc2DInfo.Converged": True,
                  "out.Nc3D": 1., "out.Nc3DInfo.Nc": 1.3, "out.Nc3DInfo.Converged": True}
        for variant, plane, surface, raw, cap in ((1, .4, 2., .4, .4), (2, .1, .2, .2, .2),
                                                  (3, math.nan, 1.25, 1.25, 1.)):
            with self.subTest(variant=variant):
                ref = engine({**fields, "out.Nc2D": cap, "out.Nc2DInfo.Pcmethod": variant,
                              "out.Nc2DInfo.PcCP": plane, "out.Nc2DInfo.PcUS": surface})
                reduced, integrated = ref["stages"][1:]
                self.assertEqual((reduced["nc"], reduced["capped"]), (raw, cap))
                self.assertEqual((integrated["nc"], integrated["capped"]), (1.3, 1.))
                self.assertIsNone(integrated["pc"])
                actual = automatic()
                actual["stages"][2].update(nc=1., capped=1., pc=1.)
                result = traces.compare_call(actual, ref)["stages"][2]
                self.assertTrue(result["capped"]["within"])
                self.assertFalse(result["nc"]["within"])

    ## @brief A saturated output alone cannot distinguish one entry from a larger count.
    def test_hall_missing_counts(self):
        for name, prefix in (("forcedThree", ""), ("crossOff", "out.")):
            with self.subTest(mode=name):
                ref = engine({prefix+"Pc2D": .1, prefix+"Nc2D": 1., prefix+"Nc3D": 1.}, name)
                for stage in ref["stages"][1:]:
                    self.assertEqual(stage["capped"], 1.)
                    self.assertIsNone(stage["nc"])
        failed = engine({"out.Pc2D": .1, "out.Nc2D": .2, "out.Nc3D": math.nan,
                         "out.Nc3DInfo.Converged": False, "out.Nc3DInfo.Nc": 1.2})
        self.assertIsNone(failed["stages"][2]["nc"])
        self.assertFalse(failed["stages"][2]["success"])

    ## @brief Contradictory caps and malformed raw observations cannot become matches.
    def test_hall_invalid_counts(self):
        fields = {"out.Pc2D": .1, "out.Nc2D": .2, "out.Nc3D": 1.,
                  "out.Nc2DInfo.Pcmethod": 2., "out.Nc2DInfo.PcUS": .2, "out.Nc3DInfo.Nc": 1.3}
        for key, value in (("out.Nc2D", 1.1), ("out.Nc3D", 1.3),
                           ("out.Nc2DInfo.PcUS", .3), ("out.Nc3DInfo.Nc", .9),
                           ("out.Nc3DInfo.Nc", True), ("out.Nc3DInfo.Nc", math.nan)):
            with self.subTest(field=key, value=value), self.assertRaises(ValueError):
                engine({**fields, key: value})

    ## @brief A reduction substituted for a 3D result cannot provide its missing integral.
    def test_hall_substitution(self):
        for code in (3.6, 3.5):
            with self.subTest(code=code):
                fields = {"Pc": .4, "out.PcMethodNum": code, "out.PcMethodMax": code,
                          "out.Pc2D": .1, "out.Nc2D": .4, "out.Nc3D": .4,
                          "out.Nc2DInfo.Pcmethod": 1., "out.Nc2DInfo.PcCP": .4,
                          "out.Nc3DInfo.Use2DNcForLargeHBREstimate": 1.,
                          "out.Nc3DInfo.Converged": True, "out.Nc3DInfo.Nc": 1.3}
                ref = engine(fields)
                self.assertEqual(ref.get("substitution"), .4)
                self.assertIsNone(ref["stages"][2]["nc"])
                self.assertIsNone(ref["stages"][2]["capped"])
                with self.assertRaises(ValueError):
                    engine({**fields, "out.Nc3D": .5})

    ## @brief Expose the pinned selector's exact 2, 2.5, 2.6 and 3.6 method distinctions.
    def test_pinned_methods(self):
        for variant, branch in ((1, 26), (2, 20), (3, 25)):
            payload = {"Pc": .01, "out.Pc2D": .02, "out.Nc2D": .01,
                       "out.PcMethodNum": branch/10, "out.PcMethodMax": 2.,
                       "out.Nc2DInfo.Pcmethod": variant, "out.Nc3D": float("nan"),
                       "out.Nc2DInfo.Violations.Inaccurate": 1.,
                       "out.Nc2DInfo.Violations.Offset": 0., "out.Nc2DInfo.Violations.Extended": 1.}
            call = engine(payload, "rawDefault")
            self.assertEqual(call["code"], branch)
            self.assertEqual(call["stages"][1]["code"], branch)
            self.assertEqual(call["stages"][1]["flags"], 101)
            self.assertFalse(call["stages"][2]["attempted"])
        payload.update({"out.PcMethodNum": 3.6, "out.PcMethodMax": 3.6, "out.Nc3D": .01})
        call = engine(payload, "rawDefault")
        self.assertEqual(call["code"], 36)
        self.assertEqual(call["substitution"], .01)
        self.assertIsNone(call["stages"][2]["nc"])
        self.assertIsNone(call["attempted"])

    ## @brief Replay only the node count recorded by the reduction, independent of adoption.
    def test_hall_observed_nodes(self):
        fields = {"Pc": 1.e-6, "out.Pc2D": 1.e-6, "out.Nc2D": 1.e-6,
                  "out.PcMethodNum": 2.5, "out.PcMethodMax": 2.5,
                  "out.Nc2DInfo.Pcmethod": 3., "out.Nc2DInfo.PcLeb": 1.e-6,
                  "out.Nc2DInfo.LebNumb": 200., "out.Nc2DInfo.PcCP": 1.e-6,
                  "out.Nc2DInfo.PcUS": 1.e-6, "out.Nc2DInfo.Converged": True}
        for nodes, requested, expected in ((5810, 50, 20), (50, 5810, None), (None, 5810, None)):
            with self.subTest(nodes=nodes, requested=requested):
                payload = {**fields, "params.deg_Lebedev": requested}
                if nodes is not None:
                    payload["out.Nc2DParams.deg_Lebedev"] = nodes
                call = engine(payload)
                self.assertEqual(call["reduction_profile"]["code"], expected)
                self.assertEqual(call["stages"][1]["code"], 25)
                checks = traces.compare_call(automatic(), call)["checks"]
                if expected is None:
                    self.assertNotIn("pinned_reduction", checks)
                else:
                    self.assertIs(checks["pinned_reduction"], False)

    ## @brief Neither failed calls nor explicit decoder skips count as measured matches.
    def test_skipped(self):
        for status in ("exception", "skipped_decode_failed"):
            reference = traces.engine_call({}, "crossOff", status)
            self.assertEqual(traces.compare_call(automatic(), reference)["status"], "driver_failed")

    ## @brief Missing operations and duplicate stage names invalidate native output.
    def test_records(self):
        body = " 0"*70
        payload = (f"decoded id 0 2\nbody 1{body}\nbody 2{body}\n"
                   "call rawPlane 0\nstage plane pc.6 - - - - -\n"
                   "call adjustedPlane 0\nstage plane pc.7 - - - - -\n")
        observation = traces.parse(payload, "id", "plane")
        self.assertEqual(observation["calls"][0]["stages"][0]["reason"], "pc.6")
        for invalid in (payload.split("call adjustedPlane")[0], payload+payload,
                        payload.replace("adjustedPlane", "rawPlane"),
                        payload.replace("body 1 0", "body 1 nan")):
            with self.assertRaises(ValueError):
                traces.parse(invalid, "id", "plane")

    ## @brief Distinguish zero, an absent number, and a typed underflow.
    def test_measure(self):
        self.assertIsNone(orbital.measure(None, 0., .001)["within"])
        underflow = orbital.measure(None, 0., .001, "pc.6")
        self.assertFalse(underflow["within"])
        self.assertEqual(underflow["state"], "positive_underflow")
        zero = orbital.measure(-0., 0., .001)
        self.assertTrue(zero["within"])
        self.assertFalse(zero["identical"])
        self.assertIsNone(zero["relative_error"])
        for cut in orbital.CUTS:
            below = math.nextafter(cut, 0.)
            self.assertFalse(orbital.measure(cut, below, .001)["decisions_match"])
            self.assertFalse(orbital.measure(below, cut, .001)["decisions_match"])
        for invalid in (float("nan"), float("inf"), -1.):
            with self.assertRaises(ValueError):
                orbital.measure(invalid, 0., .001)
