#!/usr/bin/env python3
## @file hall_geometry.py
# @brief Recompute local correlated Hall rates and counts from verified GNU Octave captures.
# @author Watson
"""Diagnose the expansion point on worksheet rows 52–54 without running the production solver."""
import argparse
import json
import math
from pathlib import Path
import sys

try:
    import numpy as np
except ImportError:
    ## @brief Report a missing optional numerical dependency before reading private data.
    np = None

if __package__:
    from . import capture, compare, native_trace, orbital, release
else:
    import capture
    import compare
    import native_trace
    import orbital
    import release

## @brief All three local integration orders used by the original experiment.
ORDERS = (10, 16, 24)
## @brief The three CDMs reaching the extended 3D calculation in the pinned study.
ROWS = (52, 53, 54)
## @brief Relative consistency limits for the captured rate and native local counts.
RATE_TOL, COUNT_TOL = 1e-8, 1e-5


## @brief Read one complete, finite binary64 matrix in the original row and column orientation.
# @param entries Parsed populated and status fields from one verified TSV.
# @param name Diagnostic within the automatic correlated 3D result.
# @param rows Expected row count.
# @param columns Expected column count.
# @return A two-dimensional array without padding or broadcasting.
def matrix(entries, name, rows, columns):
    field = "out.Nc3DInfo." + name
    result = np.full((rows, columns), np.nan)
    for (mode, key, row, column), (kind, _) in entries.items():
        if mode != "rawDefault" or key != field:
            continue
        i, j = int(row), int(column)
        if kind != "double" or not (1 <= i <= rows and 1 <= j <= columns):
            raise ValueError(f"unexpected type or size for {field}")
        result[i-1, j-1] = native_trace.scalar(entries, mode, key, i, j)
    if not np.isfinite(result).all():
        raise ValueError(f"incomplete {field}")
    return result


## @brief Differentiate near-circular Kepler propagation with six simultaneous complex steps.
# @param elements Equinoctial mean motion in rad/s, eccentricity and orientation pairs, longitude.
# @param time Elapsed seconds from the mean epoch.
# @return Cartesian state in km and km/s and its 6 by 6 derivative with respect to the elements.
def state_jacobian(elements, time):
    if elements[0] <= 0. or math.hypot(*elements[1:3]) >= .01:
        raise ValueError("expected near-circular fixture")
    step = 1e-16
    n, f, g, x, y, longitude = (elements + 1j * step * np.eye(6)).T
    a = (398600.4418 / n**2)**(1/3)
    b = 2 / (1 + x*x + y*y)
    u = np.array([1 - b*x*x, b*x*y, -b*x])
    v = np.array([b*x*y, 1 - b*y*y, b*y])
    mean = longitude + n*time
    angle = mean
    # This fixed point contracts by at most the eccentricity on real states.
    for _ in range(32):
        angle = mean + f*np.sin(angle) - g*np.cos(angle)
    c, s = np.cos(angle), np.sin(angle)
    k = (f*v - g*u) / (1 + np.sqrt(1 - f*f - g*g))
    position = (c-f)*u + (s-g)*v + (g*c-f*s)*k
    velocity = c*v - s*u - (g*s+f*c)*k
    state = np.vstack((a*position, a*n*velocity / (1 - f*c - g*s)))
    return state[:, 0].real, state.imag / step


## @brief Integrate inward conditional Gaussian speed times position density over a sphere.
# @param mean Relative Cartesian state in km and km/s.
# @param covariance Jointly propagated relative Cartesian covariance in the same units.
# @param axes Unit surface normals in columns.
# @param weights Solid-angle weights summing to four pi.
# @param radius Combined hard-body radius in km.
# @return Instantaneous expected entry rate per second.
def inward(mean, covariance, axes, weights, radius):
    position, cross = covariance[:3, :3], covariance[3:, :3]
    delta = radius * axes - mean[:3, None]
    scaled = np.linalg.solve(position, delta)
    density = np.exp(-.5 * np.sum(delta * scaled, axis=0)) / math.sqrt(
        (2*math.pi)**3 * np.linalg.det(position))
    velocity = -np.sum(axes * (mean[3:, None] + cross @ scaled), axis=0)
    conditional = covariance[3:, 3:] - cross @ np.linalg.solve(position, cross.T)
    sigma = np.sqrt(np.sum(axes * (conditional @ axes), axis=0))
    z = velocity / sigma
    cdf = np.fromiter((.5 * math.erfc(-x / math.sqrt(2)) for x in z), dtype=float)
    flux = velocity*cdf + sigma*np.exp(-.5*z*z) / math.sqrt(2*math.pi)
    return float(radius**2 * np.sum(flux * density * weights))


## @brief Reuse a captured expansion point or solve for coincident positions in whitened coordinates.
# @param mean Pair of mean equinoctial states.
# @param factor Cholesky factor used only to choose the expansion point.
# @param time Elapsed seconds at which to linearize.
# @param fixed Optional point from the captured peak.
# @return Local relative state extrapolated to the mean and the 6 by 12 Jacobian.
def linearize(mean, factor, time, fixed=None):
    center = mean if fixed is None else fixed
    for i in range(64):
        p, a = state_jacobian(center[:6], time)
        s, b = state_jacobian(center[6:], time)
        jacobian = np.column_stack((-a, b))
        shifted = s - p - jacobian @ (center - mean)
        if fixed is not None:
            return shifted, jacobian
        tangent = jacobian[:3] @ factor
        # Avoid squaring the condition number on distant, low-rate epochs.
        step, _, rank, _ = np.linalg.lstsq(tangent, shifted[:3], rcond=None)
        if rank != 3:
            raise np.linalg.LinAlgError("rank-deficient coincidence constraint")
        if i >= 3 and np.linalg.norm(s[:3] - p[:3]) < 1e-11:
            return shifted, jacobian
        center = mean - factor @ step
    raise ValueError(f"unresolved local coincidence at {time} s")


## @brief Integrate a local rate with a shifted, scaled Gauss-Hermite rule.
# @param rate Callable returning a nonnegative entry rate per second.
# @param peak Native peak time in seconds, used only for node placement.
# @param width Native peak standard deviation in seconds.
# @param order Number of time nodes.
# @return Dimensionless expected count.
def integrate(rate, peak, width, order):
    if not math.isfinite(peak) or not math.isfinite(width) or width <= 0:
        raise ValueError("invalid time scale")
    nodes, weights = np.polynomial.hermite.hermgauss(order)
    scale = math.sqrt(2) * width
    values = np.array([rate(t) for t in peak + scale*nodes])
    if not np.isfinite(values).all() or np.any(values < 0.):
        raise ValueError("invalid entry rate")
    return float(scale * np.sum(values * weights * np.exp(nodes**2)))


## @brief Compare two inward rate histories on the same nonuniform trapezoidal time mesh.
# @param times Strictly increasing epochs in seconds.
# @param observed Recorded rates per second, including any zero tails.
# @param predicted Independently evaluated rates per second at every recorded epoch.
# @return Count and signed and absolute integrated errors relative to the recorded count.
def grid_comparison(times, observed, predicted):
    if (times.ndim != 1 or len(times) < 2 or not np.isfinite(times).all()
            or np.any(np.diff(times) <= 0.)):
        raise ValueError("invalid time mesh")
    for values in (observed, predicted):
        if values.shape != times.shape or not np.isfinite(values).all() or np.any(values < 0.):
            raise ValueError("invalid rate history")
    intervals = .5 * np.diff(times)
    weights = np.r_[0., intervals] + np.r_[intervals, 0.]
    reference = math.fsum(weights * observed)
    if not reference > 0.:
        raise ValueError("expected a positive reference count")
    count = math.fsum(weights * predicted)
    return dict(count=count, relative_to_octave=count/reference - 1.,
                weighted_absolute_error=math.fsum(weights * np.abs(predicted - observed))/reference)


## @brief Require successful selection of a positive, uncapped correlated 3D count.
# @param call Automatic native or captured engine call.
# @return The selected expected entry count.
def correlated_count(call):
    stage = call["stages"][2]
    if (call["name"] != "rawDefault" or call["status"] != "returned" or call["density"] is not True
            or stage["name"] != "integrated" or stage["success"] is not True
            or not 0. < stage["nc"] < 1. or stage["nc"] != call["pc"]):
        raise ValueError("expected correlated integrated count")
    return stage["nc"]


## @brief Compare the same joint covariance at captured, marginal and joint expansion points.
# @param row Verified native and external calls for a single worksheet row.
# @param entries Full capture trace fields from the same message.
# @return Local diagnostic checks and the separate original native-to-CARA comparison.
def assess(row, entries):
    ## @brief Read a required scalar or matrix inside this row's automatic 3D capture.
    # @param name Field relative to Nc3DInfo.
    # @param rows Expected height.
    # @param columns Expected width.
    # @return Scalar, vector or matrix after removing singleton dimensions.
    def field(name, rows=1, columns=1):
        return matrix(entries, name, rows, columns).squeeze()

    native = row["native"]["calls"][0]
    reference = native_trace.engine_call(entries, "rawDefault", "returned")
    native_stage = native["stages"][2]
    supplied = correlated_count(reference)
    actual = correlated_count(native)
    samples, radius = float(field("Neph")), float(field("HBR"))
    n = int(samples)
    if (not 2 <= n <= 10000 or n != samples or supplied != field("Nc")
            or radius != 2. or field("params.GM") != 3.986004418e14):
        raise ValueError("unsupported 3D fixture")
    times, rates = field("Teph", 1, n), field("Ncdot", 1, n)
    if np.any(np.diff(times) <= 0.) or np.any(rates < 0.) or not rates.max() > 0.:
        raise ValueError("invalid reference rate history")
    idx = int(np.argmax(rates))
    time, observed = float(times[idx]), float(rates[idx])
    centers = np.vstack((field("Es01", 6, n), field("Es02", 6, n)))
    axes = field("params.vec_Lebedev", 3, 5810)
    weights = field("params.wgt_Lebedev", 5810)
    if (np.any(weights <= 0.) or abs(weights.sum() - 4*math.pi) > 1e-12 or
            np.max(abs(np.linalg.norm(axes, axis=0) - 1.)) > 1e-12):
        raise ValueError("invalid angular rule")
    mean = np.r_[field("Emean10", 6), field("Emean20", 6)]
    p, s = field("Qmean10", 6, 6), field("Qmean20", 6, 6)
    # Convert the SI sensitivity vectors to km before transformation to element space.
    gp = (field("Kmean10", 6, 6) @ (field("params.covXcorr.Gvecp", 1, 6) / 1000)
          * field("params.covXcorr.sigp"))
    gs = (field("Kmean20", 6, 6) @ (field("params.covXcorr.Gvecs", 1, 6) / 1000)
          * field("params.covXcorr.sigs"))
    cross = np.outer(gp, gs)
    zero = np.zeros_like(cross)
    covariance = np.block([[p, cross], [cross.T, s]])
    joint = np.linalg.cholesky(covariance)
    marginal = np.linalg.cholesky(np.block([[p, zero], [zero, s]]))

    ## @brief Propagate the full joint covariance regardless of the point selection rule.
    # @param t Seconds from the nominal encounter.
    # @param factor Covariance factor used by the coincidence solve.
    # @param fixed Captured pair of orbital elements if no solve is needed.
    # @return Inward entry rate per second.
    def rate(t, factor=joint, fixed=None):
        relative, derivative = linearize(mean, factor, t, fixed)
        return inward(relative, derivative @ covariance @ derivative.T, axes, weights, radius / 1000.)

    # Vary only the expansion point, keeping the time and surface rules fixed.
    frozen_history = np.array([rate(t, fixed=c) for t, c in zip(times, centers.T)])
    marginal_history = np.array([rate(t, marginal) for t in times])
    joint_history = np.array([rate(t) for t in times])
    grid = dict(epochs=n, zero_rates=int(np.count_nonzero(rates == 0.)),
                observed=grid_comparison(times, rates, rates),
                frozen=grid_comparison(times, rates, frozen_history),
                marginal=grid_comparison(times, rates, marginal_history),
                joint=grid_comparison(times, rates, joint_history))
    frozen, optimized = float(frozen_history[idx]), float(joint_history[idx])
    search = native_stage["search"]
    peak, width = search["peak_s"], search["sigma_s"]
    checks = dict(frozen_rate=orbital.close(frozen, observed, RATE_TOL),
                  recorded_count=orbital.close(grid["observed"]["count"], supplied, 1e-12),
                  joint_grid=orbital.close(grid["joint"]["count"], actual, orbital.TOL[2]))
    for key in ("frozen", "marginal"):
        checks[key + "_grid"] = orbital.close(grid[key]["count"], supplied, RATE_TOL)
        checks[key + "_history"] = grid[key]["weighted_absolute_error"] <= RATE_TOL
    integrals = []
    for order in ORDERS:
        count = integrate(rate, peak, width, order)
        checks[f"joint_{order}"] = orbital.close(count, actual, COUNT_TOL)
        integrals.append(dict(order=order, count=count, relative_to_native=count/actual - 1.,
                              relative_to_octave=count/supplied - 1.))
    alternate = integrate(lambda t: rate(t, marginal), peak, width, ORDERS[-1])
    checks["marginal_local"] = orbital.close(alternate, supplied, orbital.TOL[2])
    # Use the same denominator so that the increments sum to the signed discrepancy.
    separate = grid["marginal"]["count"]
    together = grid["joint"]["count"]
    local = integrals[-1]["count"]
    increments = dict(replay=(separate-supplied)/supplied,
                      expansion_point=(together-separate)/supplied,
                      time_integration=(local-together)/supplied,
                      remaining_native=(actual-local)/supplied)
    return dict(sheet_row=row["sheet_row"], id=row["id"], sampled_peak_s=time,
                grid=grid, relative_increments=increments,
                captured_rate=observed, fixed_rate=frozen, joint_rate=optimized,
                fixed_rate_relative=frozen/observed - 1., joint_rate_relative=optimized/observed - 1.,
                peak_s=peak, sigma_s=width, joint_integrals=integrals,
                marginal_center_count=alternate, marginal_relative_to_octave=alternate/supplied - 1.,
                native_vs_octave=orbital.measure(actual, supplied, orbital.TOL[2]), checks=checks)


## @brief Require an Octave diagnostic and preserve the original full comparison outcome.
# @param summary Combined plane and full study summary.
# @param report C++ comparison against the full capture.
# @param workbook Digest from the verified fixture manifest.
def verify_identity(summary, report, workbook):
    for item in (summary, report):
        if (item["engine"] != "octave" or item["diagnostic_only"] is not True
                or item["cara_commit"] != compare.CARA_COMMIT):
            raise ValueError("unexpected engine or source revision")
    full = summary["checks"]["full"]
    if (full["capture"] != "pass" or full["cases"] != len(release.ROWS)
            or report["schema"] != "conjkit-native-trace-1" or report["mode"] != "full"
            or report["count"] != full["cases"] or report["status"] != full["status"]
            or report["status"] not in ("fail", "pass")
            or report["manifest_sha256"] != compare.MANIFEST_SHA256
            or report["replay_sha256"] != compare.REPLAY_SHA256
            or report["workbook_sha256"] != workbook):
        raise ValueError("unexpected full study identity or status")


## @brief Bind the stored C++ study to the complete verified capture and pinned CDMs.
# @param args Study, full capture and original reference paths.
# @return The original report, verified traces for all 53 messages and verified report digest.
def verified_study(args):
    cases, digests, _ = orbital.inputs(args)
    runtime, traces, _ = release.read_capture(args.capture or args.study / "full", "octave", cases, "full")
    summary = json.loads((args.study / "summary.json").read_bytes(), object_pairs_hook=release.unique)
    full = summary["checks"]["full"]
    raw = (args.study / "native-full.json").read_bytes()
    report = json.loads(raw, object_pairs_hook=release.unique)
    verify_identity(summary, report, digests[orbital.generate.WORKBOOK])
    if (compare.digest(raw) != full["report_sha256"] or runtime["status"] != "pass"
            or report["runtime"] != runtime or len(report["records"]) != len(release.ROWS)):
        raise ValueError("mismatched or incomplete full study")
    for n, row in zip(release.ROWS, report["records"]):
        key = cases[n][0]
        if row["sheet_row"] != n or row["id"] != key or row["cdm_sha256"] != digests[key + ".cdm"]:
            raise ValueError(f"inconsistent case identity at row {n}")
    return report, traces, full["report_sha256"]


## @brief Investigate the three preselected encounters without rewriting their original scores.
# @param args Study, full capture and original reference paths.
# @return Point, rate history and integrated count comparisons.
def audit(args):
    report, traces, digest = verified_study(args)
    rows = [assess(row, traces[row["sheet_row"]][0]) for row in report["records"]
            if row["sheet_row"] in ROWS]
    return dict(diagnostic_only=True, numpy=np.__version__, cara_commit=compare.CARA_COMMIT,
                report_sha256=digest,
                full_comparison_status=report["status"],
                frozen_rate_tolerance=RATE_TOL, local_count_tolerance=COUNT_TOL,
                local_checks_passed=all(all(row["checks"].values()) for row in rows), rows=rows)


## @brief Run the optional local diagnostic without changing any comparison status.
# @return Zero for local agreement, one for disagreement, two for invalid inputs or three for missing data.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("study", "handoff", "fixtures", "capture"):
        parser.add_argument("--" + key, type=Path, required=key != "capture")
    args = parser.parse_args()
    if np is None:
        print("This optional diagnostic requires NumPy.", file=sys.stderr)
        return 3
    try:
        with np.errstate(invalid="raise", over="raise", divide="raise"):
            result = audit(args)
        print(json.dumps(result, indent=2, allow_nan=False))
    except (compare.ReferenceUnavailable, FileNotFoundError) as error:
        print(error, file=sys.stderr)
        return 3
    except release.INVALID + (capture.CaptureFailed, ArithmeticError, np.linalg.LinAlgError) as error:
        print(error, file=sys.stderr)
        return 2
    return int(not result["local_checks_passed"])


if __name__ == "__main__":
    raise SystemExit(main())
