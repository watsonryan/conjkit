#!/usr/bin/env python3
## @file hall_coefficients.py
# @brief Attribute the three local correlated count differences to Gaussian flux coefficients.
# @author Watson
"""A deterministic diagnostic on the already verified correlated Hall encounters.

Only the two endpoint Gaussian models and the direct nonlinear crossing integral
are physical model comparisons. Intermediate coefficient swaps are diagnostic.
"""
import argparse
from itertools import permutations
import json
import math
from pathlib import Path
import sys

if __package__:
    from . import capture, compare, hall_geometry as geometry, hall_nonlinear as nonlinear
    from . import hall_windows as windows, native_trace, orbital, release
else:
    import capture
    import compare
    import hall_geometry as geometry
    import hall_nonlinear as nonlinear
    import hall_windows as windows
    import native_trace
    import orbital
    import release

## @brief Optional numerical dependency of the local offline study.
np = geometry.np
## @brief Independent groups of coefficients in the conditional Gaussian flux.
GROUPS = ("position_mean", "position_covariance", "conditional_drift", "conditional_covariance")


## @brief Factor one linearized Cartesian Gaussian into position and conditional velocity laws.
# @param mean Epoch elements of both objects.
# @param locator Covariance used to choose the coincidence point.
# @param joint Joint covariance including the common density response in every run.
# @param time Seconds relative to the CDM epoch.
# @return Mean position, positional covariance, velocity intercept and slope, residual covariance.
def coefficients(mean, locator, joint, time):
    state, jacobian = geometry.linearize(mean, np.linalg.cholesky(locator), time)
    covariance = jacobian @ joint @ jacobian.T
    position, cross = covariance[:3, :3], covariance[3:, :3]
    slope = np.linalg.solve(position, cross.T).T
    intercept = state[3:] - slope @ state[:3]
    conditional = covariance[3:, 3:] - slope @ cross.T
    return state[:3], position, (intercept, slope), conditional


## @brief Generate a hemisphere-split product quadrature around the line of approach.
# @param direction Relative conditional velocity at zero separation.
# @param order Polar order in each hemisphere. The azimuthal order is twice this.
# @return Unit normal columns and corresponding solid angles.
def surface(direction, order):
    unit = direction / np.linalg.norm(direction)
    tangent = np.cross(unit, np.eye(3)[np.argmin(abs(unit))])
    tangent /= np.linalg.norm(tangent)
    u, w = np.polynomial.legendre.leggauss(order)
    cosine = np.r_[.5*(u-1), .5*(u+1)]
    angle = np.arange(2*order)*math.pi/order
    ring = np.outer(np.cos(angle), tangent) + np.outer(np.sin(angle), np.cross(unit, tangent))
    normals = (cosine[:, None, None]*unit +
               np.sqrt(1-cosine**2)[:, None, None]*ring[None, :, :])
    return normals.reshape(-1, 3).T, np.repeat(np.tile(w, 2)*math.pi/(2*order), 2*order)


## @brief Evaluate all sixteen substitutions at fixed time on the same surface grid.
# @param models Two Gaussian models differing only in their chosen expansion point.
# @param radius Combined radius in kilometers.
# @param axes Unit normal columns.
# @param weights Solid angle per node.
# @return Inward rates per second, indexed by four coefficient bits in GROUPS order.
def flux(models, radius, axes, weights):
    density, inward = [], []
    for pair in range(4):
        i, j = pair & 1, pair >> 1
        delta = radius*axes - models[i][0][:, None]
        position = models[j][1]
        q = np.sum(delta*np.linalg.solve(position, delta), axis=0)
        density.append(np.exp(-.5*q)/math.sqrt((2*math.pi)**3*np.linalg.det(position)))
        intercept, slope = models[i][2]
        speed = -np.sum(axes*(intercept[:, None] + slope @ (radius*axes)), axis=0)
        sigma = np.sqrt(np.sum(axes*(models[j][3] @ axes), axis=0))
        z = speed/sigma
        cdf = np.fromiter((.5*math.erfc(-x/math.sqrt(2.)) for x in z), dtype=float)
        inward.append(speed*cdf + sigma*np.exp(-.5*z*z)/math.sqrt(2*math.pi))
    rate = radius**2*((np.asarray(inward)*weights) @ np.asarray(density).T)
    if not np.isfinite(rate).all() or np.any(rate < 0.):
        raise ValueError("invalid inward rate")
    return rate.ravel()


## @brief Integrate every substitution on a common mesh without probing beyond the shared window.
# @param matrices Verified orbital elements and covariance roles.
# @param radius Sphere radius in km.
# @param search Native peak and width used for time node placement only.
# @param support Common offset range in seconds.
# @param temporal Gauss-Hermite order.
# @param angular Tensor rule order or the fixed external node set.
# @return Integrated counts for all combinations.
def integrate(matrices, radius, search, support, temporal, angular):
    locator = np.asarray(matrices["octave_locator_covariance"])
    joint = np.asarray(matrices["reconstructed_joint_covariance"])
    mean = np.asarray(matrices["epoch_mean"])
    nodes, weights = np.polynomial.hermite.hermgauss(temporal)
    scale = math.sqrt(2.)*search["sigma_s"]
    times = search["peak_s"] + scale*nodes
    if not support[0] <= times[0] < times[-1] <= support[1]:
        raise ValueError("time nodes exceed the shared window")
    rows = []
    for time in times:
        models = [coefficients(mean, matrix, joint, time) for matrix in (locator, joint)]
        mesh = surface(models[1][2][0], angular) if isinstance(angular, int) else angular
        rows.append(flux(models, radius, *mesh))
    return scale*((weights*np.exp(nodes**2)) @ np.asarray(rows))


## @brief Average marginal changes across all update orders to allocate interactions symmetrically.
# @param counts Integrated counts for all sixteen coefficient combinations.
# @return Additive contributions to joint-centered minus marginal-centered count.
def contributions(counts):
    if len(counts) != 16 or not all(math.isfinite(x) and x >= 0. for x in counts):
        raise ValueError("incomplete or invalid coefficient profile")
    parts = {key: [] for key in GROUPS}
    for order in permutations(range(4)):
        mask = 0
        for bit in order:
            updated = mask | (1 << bit)
            parts[GROUPS[bit]].append(counts[updated]-counts[mask])
            mask = updated
    return {key: math.fsum(values)/24 for key, values in parts.items()}


## @brief Compare analytic centers and a direct nonlinear crossing on one verified encounter.
# @param row Native recorded call and its original engine counterpart.
# @param entries Matched external trace entries.
# @param raw Verified CDM bytes.
# @return Local attribution, numerical consistency checks and original external comparison.
def assess(row, entries, raw):
    identity = windows.identity(raw, row)
    mean, factor, radius = nonlinear.model(raw)
    captured, matrices = windows.capture_model(entries, mean, factor, radius)
    native = row["native"]["calls"][0]
    engine = native_trace.engine_call(entries, "rawDefault", "returned")
    actual, reference = map(geometry.correlated_count, (native, engine))
    search = native["stages"][2]["search"]
    support = windows.overlap((search["begin_s"], search["end_s"]), captured)
    axes = geometry.matrix(entries, "params.vec_Lebedev", 3, 5810)
    weights = geometry.matrix(entries, "params.wgt_Lebedev", 5810, 1).ravel()
    if (np.any(weights <= 0.) or abs(weights.sum()-4*math.pi) > 1.e-12 or
            np.max(abs(np.linalg.norm(axes, axis=0)-1.)) > 1.e-12):
        raise ValueError("invalid recorded surface quadrature")
    profiles = {}
    for temporal, angular in ((24, (axes, weights)), (24, 24), (24, 48), (32, 48)):
        key = f"t{temporal}_a{angular if isinstance(angular, int) else 'recorded'}"
        profiles[key] = integrate(matrices, radius, search, support, temporal, angular).tolist()
    # Independent Kepler propagation directly on the contact sphere, without Gaussian flux.
    time, center, rotation, _ = nonlinear.locate(mean, factor)
    direct = windows.integrate(mean, rotation, center, time, radius, support, 0.)
    count = direct["count"]
    fine = profiles["t32_a48"]
    checks = dict(direct=orbital.close(actual, count, orbital.TOL[2]))
    for label, values in profiles.items():
        checks[label] = all(orbital.close(a, b, nonlinear.STABILITY) for a, b in zip(values, fine))
    steps = dict(recorded_to_local_marginal=fine[0]-reference, **contributions(fine),
                 joint_to_nonlinear=count-fine[15], nonlinear_to_native=actual-count)
    checks["closure"] = orbital.close(math.fsum(steps.values()), actual-reference, 1.e-12)
    return dict(sheet_row=row["sheet_row"], id=row["id"], cdm_sha256=row["cdm_sha256"],
                identity=identity, support_s=support, native=actual, octave=reference,
                direct_crossings=direct, profiles=profiles, checks=checks,
                original_comparison=orbital.measure(actual, reference, orbital.TOL[2]),
                relative_increments={k: v/reference for k, v in steps.items()})


## @brief Run the preselected rows of a verified full capture.
# @param args Handoff, original messages, study and capture locations.
# @return Diagnostic status separate from the original full trace status.
def audit(args):
    report, traces, digest = geometry.verified_study(args)
    if report["offset_s"] != 37:
        raise ValueError("unexpected TAI offset")
    results = []
    for row in report["records"]:
        number = row["sheet_row"]
        if number in geometry.ROWS:
            path = args.fixtures/(row["id"]+".cdm")
            results.append(assess(row, traces[number][0], compare.reference_bytes(path, row["cdm_sha256"])))
    if tuple(row["sheet_row"] for row in results) != geometry.ROWS:
        raise ValueError("unexpected correlated inventory")
    return dict(diagnostic_only=True, numpy=np.__version__, cara_commit=compare.CARA_COMMIT,
                report_sha256=digest, full_comparison_status=report["status"],
                coefficient_bits=GROUPS, stability_tolerance=nonlinear.STABILITY, rows=results,
                local_checks_passed=all(all(r["checks"].values()) for r in results))


## @brief Print this optional local comparison.
# @return Zero for local consistency, one for disagreement, two for invalid, three for missing data.
def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for name in ("handoff", "fixtures", "study", "capture"):
        parser.add_argument("--"+name, type=Path, required=name != "capture")
    args = parser.parse_args()
    if np is None:
        return 3
    try:
        with np.errstate(invalid="raise", divide="raise", over="raise"):
            report = audit(args)
        print(json.dumps(report, indent=2, allow_nan=False))
    except (compare.ReferenceUnavailable, FileNotFoundError) as error:
        print(error, file=sys.stderr)
        return 3
    except release.INVALID + (capture.CaptureFailed, ArithmeticError, np.linalg.LinAlgError) as error:
        print(error, file=sys.stderr)
        return 2
    return int(not report["local_checks_passed"])


if __name__ == "__main__":
    raise SystemExit(main())
