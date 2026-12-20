## @file test_maneuver.py
# @brief Check the single-pass maneuver example against independent dynamics and disk quadrature.
# @author Watson
import copy
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np
import maneuver


## @brief Demonstration with two secondary encounters in addition to the CDM target.
PLAN = Path(__file__).with_name("demo") / "plan.json"
## @brief Native example executable, explicitly enabled for integration checks.
DRIVER = os.environ.get("CONJKIT_MANEUVER")


## @brief Independent fixed-step two-body reference using classical RK4.
# @param initial Position and velocity at reference epoch, in SI units.
# @param elapsed Signed seconds from the starting state.
# @return Six inertial state components at the requested time.
def flow(initial, elapsed):
    state = np.asarray(initial, dtype=float)
    count = max(1, math.ceil(abs(elapsed) / 0.5))
    step = elapsed / count

    ## @brief Scale the independent gravitational state derivative by the integration step.
    # @param x Trial state at an RK4 stage.
    # @return Six-dimensional increment.
    def delta(x):
        return np.concatenate([x[3:], -3.986004418e14 * x[:3] / np.linalg.norm(x[:3])**3]) * step

    for _ in range(count):
        a = delta(state)
        b = delta(state + .5 * a)
        c = delta(state + .5 * b)
        d = delta(state + c)
        state = state + (a + 2 * b + 2 * c + d) / 6
    return state


## @brief Independent Gaussian chord integral for the first two coplanar demo encounters.
# @param miss_m In-plane displacement along the major geometric separation.
# @param sigma_r Combined in-plane radial standard deviation in meters.
# @return Gaussian probability in the combined 30 m disk.
def disk(miss_m, sigma_r):
    nodes, weights = np.polynomial.legendre.leggauss(96)
    theta = nodes * math.pi / 2
    x, y = 30 * np.sin(theta), 30 * np.cos(theta)
    density = np.exp(-.5 * ((x - miss_m) / sigma_r)**2) / (math.sqrt(2 * math.pi) * sigma_r)
    chord = [math.erf(height / (math.sqrt(2) * 31.)) for height in y]
    return float(np.dot(weights, y * density * chord) * math.pi / 2)


## @brief Independent classical orbital elements for the noncircular demonstration ellipses.
# @param state Common-epoch inertial state.
# @param seconds Signed drift interval.
# @return Advanced state in the original inertial frame.
def kepler(state, seconds):
    mu = 3.986004418e14
    r, v = state[:3], state[3:]
    h = np.cross(r, v)
    radius = np.linalg.norm(r)
    a = 1 / (2 / radius - np.dot(v, v) / mu)
    direction = np.cross(v, h) / mu - r / radius
    e = np.linalg.norm(direction)
    basis = np.column_stack([direction/e, np.cross(h, direction/e)/np.linalg.norm(h)])
    anomaly = math.atan2(np.dot(r, v)/math.sqrt(mu*a), 1 - radius/a)
    mean = anomaly - e*math.sin(anomaly) + seconds*math.sqrt(mu/a**3)
    angle = mean
    for _ in range(6):
        angle -= (angle - e*math.sin(angle) - mean)/(1 - e*math.cos(angle))
    c, s, b = math.cos(angle), math.sin(angle), math.sqrt(1-e**2)
    rate = math.sqrt(mu/a)/(1 - e*c)
    return np.concatenate([a * (basis @ [c - e, b*s]), rate * (basis @ [-s, b*c])])


## @brief Independent co-rotating axes in GCRF.
# @param state Simultaneous position and velocity.
# @return Matrix with radial, transverse and normal columns.
def local(state):
    r = state[:3] / np.linalg.norm(state[:3])
    h = np.cross(r, state[3:])
    n = h / np.linalg.norm(h)
    return np.column_stack([r, np.cross(n, r), n])


## @brief Independent two-dimensional polar quadrature for every 30 m circle in the demo.
# @param p Protected state at closest approach.
# @param s Other state at closest approach.
# @return Probability integrated directly in a nonprincipal-axis plane.
def polar(p, s):
    r, v = (s-p)[:3], (s-p)[3:]
    n = v / np.linalg.norm(v)
    x = np.cross(n, [0., 0., 1.])
    x /= np.linalg.norm(x)
    plane = np.stack([x, np.cross(n, x)])
    # Both synthetic position blocks are diag(450, 10, 480.5) in their own local frames.
    basis = plane @ np.column_stack([local(p), local(s)])
    cov = (basis * ([450., 10., 480.5]*2)) @ basis.T
    nodes, weights = np.polynomial.legendre.leggauss(24)
    radius = (nodes+1) * 15.
    angles = 2*math.pi*np.arange(128)/128.
    offsets = np.stack([np.cos(angles), np.sin(angles)], axis=1)
    delta = radius[:, None, None] * offsets - plane @ r
    quadratic = np.sum((delta @ np.linalg.inv(cov)) * delta, axis=2)
    integrand = np.exp(-.5 * quadratic).mean(axis=1) * radius
    return float(np.dot(weights, integrand) * 15. / math.sqrt(np.linalg.det(cov)))


## @brief Controls for physical interpretation, coverage and input freshness.
class Maneuver(unittest.TestCase):
    ## @brief Run an edited plan from a temporary directory without altering the original.
    # @param plan Edited JSON object.
    # @param cdm Optional replacement CDM.
    # @return Complete native screen or a validation failure.
    def evaluate(self, plan, cdm=None):
        data = copy.deepcopy(plan)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "plan.json"
            raw = (PLAN.parent / data["cdm"]).read_bytes() if cdm is None else cdm
            data["cdm"] = "input.cdm"
            (path.parent / "input.cdm").write_bytes(raw)
            path.write_text(json.dumps(data))
            return maneuver.load(path, DRIVER)

    ## @brief Invalid or incomplete requests must fail before any output is drawn.
    def test_coverage(self):
        for edit in ({"sha256": "0"*64}, {"catalog": []}, {"required": ["TEST-2"]},
                     {"coast_coverage_s": [-60, 60]}, {"window_s": [-60, 61]},
                     {"leads_s": [60]}, {"dv_mps": [0.]}, {"dv_mps": [0.1, 0.1]},
                     {"model": "shared"}, {"epoch_utc": "2024-03-01T00:00:00Z"},
                     {"cut": False}, {"message_id": "stale"}):
            with self.subTest(edit=edit), self.assertRaises(ValueError):
                self.evaluate(dict(json.loads(PLAN.read_bytes()), **edit))

    ## @brief Reject unknown policies and repeated inventory labels, retaining no unused JSON.
    @unittest.skipUnless(DRIVER, "set CONJKIT_MANEUVER to the built example")
    def test_schema(self):
        plan = json.loads(PLAN.read_bytes())
        for mutation in ("extra", "nested", "duplicate", "tag"):
            data = copy.deepcopy(plan)
            if mutation == "extra":
                data["max_burn"] = 0.005
            elif mutation == "nested":
                data["catalog"][0]["tai"] = math.nan
            elif mutation == "duplicate":
                data["catalog"][1]["object"] = data["required"][2] = "TEST-11"
            else:
                data["documentation"] = {"invalid": math.nan}
            with self.subTest(mutation=mutation), self.assertRaises(ValueError):
                self.evaluate(data)
        with self.assertRaises(ValueError):
            maneuver.unique([("model", "shared"), ("model", "independent-frozen-RTN")])

    ## @brief Reject visually ambiguous aliases before they can hide a new threshold crossing.
    def test_display_identity(self):
        for name in ("TEST-1 ", " TEST-11", "TEST-11\n", "TEST-11\u200b"):
            data = json.loads(PLAN.read_bytes())
            data["catalog"][1]["object"] = data["required"][2] = name
            with self.subTest(name=name), self.assertRaises(ValueError):
                maneuver.sources(PLAN, data)

    ## @brief Invalid states, rejected covariances and unbracketed passes may never count as clear.
    @unittest.skipUnless(DRIVER, "set CONJKIT_MANEUVER to the built example")
    def test_native_failures(self):
        for mutation in ("unbound", "slow", "covariance", "window", "tail", "noop", "protected"):
            plan = json.loads(PLAN.read_bytes())
            sat = plan["catalog"][0]
            cdm = (PLAN.parent / plan["cdm"]).read_bytes()
            if mutation == "unbound":
                sat["state"][4] *= 2.
            elif mutation == "slow":
                sat["state"] = [7000100., 0., 0., 0., 7500., 0.]
            elif mutation == "covariance":
                sat["cov_rtn_m2"][0][0] = -1.
            elif mutation == "window":
                plan["window_s"] = [-10., 10.]
            elif mutation == "tail":
                sat["state"][2] = 5000.
            elif mutation == "noop":
                plan["dv_mps"] = [1.e-30]
            else:
                cdm = cdm.replace(b"MANEUVERABLE = YES", b"MANEUVERABLE = NO")
                plan["sha256"] = hashlib.sha256(cdm).hexdigest()
            with self.subTest(mutation=mutation), self.assertRaises(ValueError):
                self.evaluate(plan, cdm)

    ## @brief Verify every catalog obligation, inclusive threshold and the no-burn controls.
    @unittest.skipUnless(DRIVER, "set CONJKIT_MANEUVER to the built example")
    def test_completeness(self):
        result = maneuver.load(PLAN, DRIVER)
        coast = result["coast"]["screens"]
        self.assertEqual([s["object"] for s in coast], ["TEST-2", "TEST-11", "TEST-12"])
        for s, t, miss in zip(coast, [0., 25., -15.], [100., 235., math.hypot(215., 100.)]):
            self.assertAlmostEqual(s["tca_s"], t, places=8)
            self.assertAlmostEqual(s["miss_m"], miss, places=5)
        self.assertTrue(math.isclose(coast[0]["pc"], disk(100., 30.), rel_tol=1e-12))
        self.assertEqual(len(result["candidates"]), 60)
        for row in result["candidates"]:
            self.assertEqual([s["object"] for s in row["screens"]], result["required"])
            self.assertEqual(row["worst_pc"], max(s["pc"] for s in row["screens"]))
            self.assertEqual(row["target_pc"], row["screens"][0]["pc"])
            self.assertEqual(row["new"], [s["object"] for s, c in zip(row["screens"], coast)
                                          if c["pc"] < result["cut"] <= s["pc"]])
        on_cut = self.evaluate(dict(json.loads(PLAN.read_bytes()), cut=coast[0]["pc"]))
        self.assertTrue(on_cut["coast"]["screens"][0]["above"])

    ## @brief Recompute the complete demo grid using separate orbital elements and disk integration.
    @unittest.skipUnless(DRIVER, "set CONJKIT_MANEUVER to the built example")
    def test_all_pairs(self):
        result = maneuver.load(PLAN, DRIVER)
        nominal = np.array([7e6, 0., 0., 0., 7500., 0.])
        others = [np.array([7000100., 0., 0., 0., -7500., 0.])]
        others.extend(np.asarray(sat["state"]) for sat in result["catalog"])
        for row in [result["coast"], *result["candidates"]]:
            lead, dv = row["lead_s"], row["dv_mps"]
            primary = nominal
            if lead:
                at_burn = kepler(nominal, -lead)
                at_burn[3:] += dv * local(at_burn)[:, 1]
                primary = kepler(at_burn, lead)
            for entry, other in zip(row["screens"], others):
                with self.subTest(lead=lead, dv=dv, object=entry["object"]):
                    t = 0.
                    for _ in range(5):
                        p, s = kepler(primary, t), kepler(other, t)
                        r, v = (s-p)[:3], (s-p)[3:]
                        t -= np.dot(r, v) / np.dot(v, v)
                    self.assertAlmostEqual(entry["tca_s"], t, delta=1e-9)
                    self.assertAlmostEqual(entry["miss_m"], np.linalg.norm(r), delta=1e-6)
                    self.assertAlmostEqual(entry["speed_mps"], np.linalg.norm(v), delta=1e-7)
                    pc = polar(p, s)
                    self.assertTrue(math.isclose(entry["pc"], pc, rel_tol=1e-7))
                    self.assertEqual(entry["above"], pc >= result["cut"])

    ## @brief Reconstruct a signed burn, its displaced minimum and a new secondary threshold crossing.
    @unittest.skipUnless(DRIVER, "set CONJKIT_MANEUVER to the built example")
    def test_introduced(self):
        result = maneuver.load(PLAN, DRIVER)
        row = result["candidates"][0]
        self.assertEqual((row["lead_s"], row["dv_mps"]), (3600, -.075))
        self.assertLess(row["target_pc"], result["cut"])
        self.assertEqual(row["new"], ["TEST-11"])
        burn = flow([7e6, 0., 0., 0., 7500., 0.], -3600.)
        tangent = np.array([-burn[1], burn[0], 0.]) / np.linalg.norm(burn[:3])
        burn[3:] -= .075 * tangent
        primary = flow(burn, 3600.)
        for entry, initial in zip(row["screens"][:2],
                                  [[7000100., 0., 0., 0., -7500., 0.], result["catalog"][0]["state"]]):
            t = 0.
            for _ in range(5):
                p, s = flow(primary, t), flow(initial, t)
                r, v = (s - p)[:3], (s - p)[3:]
                t -= np.dot(r, v) / np.dot(v, v)
            miss = np.linalg.norm(r)
            self.assertAlmostEqual(entry["tca_s"], t, places=9)
            self.assertAlmostEqual(entry["miss_m"], miss, places=5)
            sigma = math.sqrt(sum(10. + 440. * np.dot(state[:3], r)**2
                                  / (np.dot(state[:3], state[:3]) * miss**2) for state in (p, s)))
            self.assertTrue(math.isclose(entry["pc"], disk(miss, sigma), rel_tol=1e-6))


if __name__ == "__main__":
    unittest.main()
