#!/usr/bin/env python3
## @file hall_windows.py
# @brief Search adjacent orbital revolutions and audit temporal support of correlated Hall branches.
# @author Watson
"""An offline deterministic study of three pinned Gaussian encounter models.

Estimate the local crossing count only for roots inside both reported windows.
The wider survey checks for other low-cost coincidences and reports out-of-window
roots separately. No finite mesh or quadrature proves global branch isolation.
"""
import argparse
from datetime import datetime
import json
import math
from pathlib import Path
import sys

if __package__:
    from . import capture, compare, hall_geometry as geometry, hall_nonlinear as nonlinear
    from . import native_trace, orbital, release
else:
    import capture
    import compare
    import hall_geometry as geometry
    import hall_nonlinear as nonlinear
    import native_trace
    import orbital
    import release

## @brief Optional NumPy dependency of the validation-only nonlinear orbit solver.
np = nonlinear.np
## @brief Original dominant-branch survey separation criterion in squared standard errors.
SEPARATION = 60.
## @brief Native and capture transforms compared in units of marginal standard deviations.
STANDARDIZED = 1.e-8


## @brief Bind the controlled UTC epoch, frame, state units and actual native inputs.
# @param raw Original verified CDM bytes for one of the three 2021 encounters.
# @param row Native and external driver records for this message.
# @return The physical identity and maximum transformed input differences in SI.
def identity(raw, row):
    header, first, second = {}, {}, {}
    objects = iter((first, second))
    current = header
    for line in raw.decode("utf-8-sig").splitlines():
        key, sep, value = line.partition("=")
        if not sep:
            continue
        name = key.strip()
        if name == "OBJECT":
            current = next(objects, None)
            if current is None:
                raise ValueError("unexpected object count")
        current[name] = value.strip()
    stamp = datetime.strptime(header["TCA"], "%Y-%m-%dT%H:%M:%S.%f")
    elapsed = stamp-datetime(1970, 1, 1)
    tai = ((elapsed.days*86400+elapsed.seconds+37)*1_000_000+elapsed.microseconds)*1000
    if stamp.year != 2021 or row["native"]["tai_ns"] != tai or row["native"]["id"] != row["id"]:
        raise ValueError("time origin or message identity mismatch")
    ids = [obj["OBJECT_DESIGNATOR"] for obj in (first, second)]
    if not row["id"].startswith("_conj_".join(ids)+"_"):
        raise ValueError("ordered object mismatch")
    native = row["native"]["decoded"]
    engine = row["reference"]["decoded"]
    radius = nonlinear.generate.quantity(header, "COMMENT HBR", "m")
    if native["HBR"] != radius or engine["HBR"] != radius:
        raise ValueError("radius mismatch")
    for i, obj in enumerate((first, second), start=1):
        if obj["REF_FRAME"] != "EME2000":
            raise ValueError("unsupported input frame")
        for symbol, unit, prefix in (("", "km", "r"), ("_DOT", "km/s", "v")):
            for axis, name in enumerate("XYZ", start=1):
                actual = nonlinear.generate.quantity(obj, name+symbol, unit, 1000)
                field = f"{prefix}{i}.{axis}"
                if actual != native[field] or actual != engine[field]:
                    raise ValueError("decoded SI state mismatch")
    fields = [f"C{i}.{j}" for i in (1, 2) for j in range(1, 37)]
    fields += [f"Gvec{r}.{i}" for r in "ps" for i in range(1, 7)]+["sigp", "sigs"]
    if any(not orbital.close(native[k], engine[k], 1.e-12) for k in fields):
        raise ValueError("decoded covariance or response mismatch")
    difference = max(abs((native[k]-engine[k])/engine[k]) for k in fields if engine[k])
    return dict(tca_tai_ns=tai, tca_utc=header["TCA"], frame="EME2000",
                objects=ids, radius_m=radius, largest_input_relative_difference=difference)


## @brief Compare independently decoded CDM elements with both captured covariance roles.
# @param mean Twelve epoch elements in mean-motion, eccentricity, tilt, longitude order per object.
# @param factor Direct CDM map from standard errors to elements.
# @param saved Captured epoch elements.
# @param locator Captured independent covariance used to locate coincidence.
# @param joint Captured joint covariance used in both final relative uncertainty calculations.
# @return Largest absolute mismatch in standardized means and covariance entries.
def consistency(mean, factor, saved, locator, joint):
    actual = factor @ factor.T
    independent = actual.copy()
    independent[:6, 6:] = independent[6:, :6] = 0.
    sigma = np.sqrt(np.diag(actual))
    if np.any(sigma <= 0.):
        raise ValueError("degenerate epoch covariance")
    delta = mean - saved
    for i in (5, 11):
        delta[i] = math.remainder(delta[i], 2*math.pi)
    units = np.outer(sigma, sigma)
    errors = dict(mean=float(np.max(abs(delta/sigma))),
                  locator=float(np.max(abs((independent-locator)/units))),
                  final=float(np.max(abs((actual-joint)/units))))
    if not all(math.isfinite(x) and x <= STANDARDIZED for x in errors.values()):
        raise ValueError("CDM and captured distributions disagree")
    return errors


## @brief Recover seconds and separate covariance matrices for the two distinct calculations.
# @param entries Verified automatic Octave capture for the same object pair.
# @param mean Independent CDM elements.
# @param factor Direct epoch factor.
# @param radius Hard-body radius in kilometers.
# @return Capture support, both covariance roles and standardized comparisons.
def capture_model(entries, mean, factor, radius):
    ## @brief Read a required value with exact dimensions.
    def read(name, rows=1, columns=1):
        return geometry.matrix(entries, name, rows, columns).squeeze()

    samples = float(read("Neph"))
    if (not 2 <= samples <= 10000 or not samples.is_integer() or
            read("HBR") != 1000*radius or read("params.GM") != 1.e9*nonlinear.MU):
        raise ValueError("invalid sample count, HBR or gravity")
    times = read("Teph", 1, int(samples))
    if not np.all(np.diff(times) > 0.):
        raise ValueError("invalid captured time axis")
    saved = np.r_[read("Emean10", 6), read("Emean20", 6)]
    p, s = read("Qmean10", 6, 6), read("Qmean20", 6, 6)
    locator = np.block([[p, np.zeros_like(p)], [np.zeros_like(s), s]])
    drivers = []
    for index, role in ((1, "p"), (2, "s")):
        mapping = read(f"Kmean{index}0", 6, 6)
        driver = read("params.covXcorr.Gvec"+role, 1, 6)
        drivers.append((mapping @ (driver/1000))*read("params.covXcorr.sig"+role))
    cross = np.outer(*drivers)
    joint = np.block([[p, cross], [cross.T, s]])
    mismatch = consistency(mean, factor, saved, locator, joint)
    return (float(times[0]), float(times[-1])), dict(
        elements=["rad/s", "1", "1", "1", "1", "rad"]*2,
        octave_locator_covariance=locator.tolist(),
        reconstructed_joint_covariance=joint.tolist(), epoch_mean=saved.tolist(),
        direct_joint_covariance=(factor @ factor.T).tolist(), standardized_errors=mismatch)


## @brief Retain the final relative covariance separately for each choice of coincidence point.
# @param matrices Independently checked epoch moments from the capture.
# @param epoch Time in seconds relative to the CDM epoch.
# @return Relative state covariances in Cartesian kilometers and kilometers per second.
def final_covariance(matrices, epoch):
    mean = np.asarray(matrices["epoch_mean"])
    joint = np.asarray(matrices["reconstructed_joint_covariance"])
    result = dict(epoch_s=epoch, units=["km"]*3+["km/s"]*3)
    for name, key in (("marginal_locator", "octave_locator_covariance"),
                      ("joint_locator", "reconstructed_joint_covariance")):
        factor = np.linalg.cholesky(matrices[key])
        _, jacobian = geometry.linearize(mean, factor, epoch)
        result[name] = (jacobian @ joint @ jacobian.T).tolist()
    return result


## @brief Rank all interior stationary candidates over a padded, independently sampled window.
# @param mean Independent CDM elements.
# @param factor Map from standardized errors.
# @param domain Padded survey limits in seconds relative to TCA.
# @param count Number of partitions.
# @param shift Offset of the interior nodes as a fraction of a partition.
# @return Ordered pairs of estimated squared standardized distance and candidate epoch.
def survey(mean, factor, domain, count, shift):
    begin, end = domain
    times = begin + (np.arange(count)+shift)*((end-begin)/count)
    pos, jacobian = nonlinear.evaluate(nonlinear.relative, np.tile(mean, (count, 1)), times, factor)
    tangent = jacobian[:, :, :-1]
    # Batched thin QR solves the minimum-norm linearized constraint without normal equations.
    upper = np.linalg.qr(tangent.transpose(0, 2, 1), mode="r")
    rhs = np.linalg.solve(upper.transpose(0, 2, 1), pos[:, :, None])[:, :, 0]
    cost = np.sum(rhs*rhs, axis=1)
    if not np.isfinite(cost).all():
        raise ValueError("nonfinite survey distance")
    low = np.flatnonzero((cost[1:-1] < cost[:-2]) & (cost[1:-1] < cost[2:]))+1
    return [(float(cost[i]), float(times[i])) for i in low]


## @brief Solve the coincidence at fixed time by an equality-constrained linearization.
# @param mean Original element means.
# @param factor Joint uncertainty map.
# @param epoch Time in seconds.
# @return Cost derivative, fitted standard errors, tangent map and relative velocity.
def fixed(mean, factor, epoch):
    errors = np.zeros(12)
    for _ in range(64):
        point = mean + factor @ errors
        p, a = geometry.state_jacobian(point[:6], epoch)
        s, b = geometry.state_jacobian(point[6:], epoch)
        position, velocity = (s-p)[:3], (s-p)[3:]
        tangent = np.column_stack((-a[:3], b[:3])) @ factor
        q, r = np.linalg.qr(tangent.T)
        fit = np.linalg.solve(r.T, tangent @ errors-position)
        trial = q @ fit
        if np.max(abs(position)) < nonlinear.RESIDUAL and np.linalg.norm(trial-errors) < 1.e-8:
            # For z = J^T lambda, d(z^T z)/dt = -2 lambda^T v on the constraint.
            slope = float(-2*np.linalg.solve(r, fit) @ velocity)
            return slope, errors, tangent, velocity
        errors = trial
    raise ValueError("unresolved fixed-time coincidence")


## @brief Keep each local solve bracketed so it cannot converge on another revolution.
# @param mean Original element means.
# @param factor Joint uncertainty map.
# @param seed Candidate epoch from the geometric survey.
# @return Stationary point evidence, coordinate rotation and standardized center.
def coincidence(mean, factor, seed):
    half = (2*math.pi/mean[0])/16
    grid = np.linspace(seed-half, seed+half, 17)
    slopes = np.array([fixed(mean, factor, t)[0] for t in grid])
    intervals = np.flatnonzero((slopes[:-1] < 0.) & (slopes[1:] >= 0.))
    if len(intervals) != 1 or not np.isfinite(slopes).all():
        raise ValueError("ambiguous or missing local minimum")
    first = int(intervals[0])
    low, high = grid[first:first+2]
    while high-low > 1.e-7:
        mid = (low+high)/2
        if fixed(mean, factor, mid)[0] < 0.:
            low = mid
        else:
            high = mid
    time = float((low+high)/2)
    slope, errors, tangent, velocity = fixed(mean, factor, time)
    # Eliminate time in a deterministic transverse basis. QR picks two independent errors.
    axis = velocity / np.linalg.norm(velocity)
    normal = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
    normal /= np.linalg.norm(normal)
    plane = np.vstack((normal, np.cross(axis, normal)))
    basis = np.linalg.qr((plane @ tangent).T, mode="complete")[0]
    point = mean + factor @ errors
    # Use a second Kepler solver with time differentiated separately as a cross-check.
    check, jacobian = nonlinear.evaluate(nonlinear.relative, point[None, :], time, factor)
    mismatch = float(np.linalg.norm(jacobian[0, :, -1]-velocity))
    residual = float(np.max(abs(check)))
    if residual > nonlinear.RESIDUAL or mismatch > 1.e-11:
        raise ValueError("independent Kepler solutions disagree")
    root = dict(seconds=time, bracket_s=[float(low), float(high)], cost=float(errors @ errors),
                slope_per_s=slope, residual_km=residual, relative_speed_km_s=float(np.linalg.norm(velocity)),
                speed_discrepancy_km_s=mismatch)
    return root, basis, basis.T @ errors


## @brief Check a pair of finite, strictly increasing intervals and return their intersection.
# @param native C++ time window in seconds.
# @param captured Recorded integration support in seconds.
# @return Positive common support.
def overlap(native, captured):
    if not all(math.isfinite(x) for x in (*native, *captured)):
        raise ValueError("nonfinite window")
    common = max(native[0], captured[0]), min(native[1], captured[1])
    if not common[0] < common[1]:
        raise ValueError("no shared time interval")
    return common


## @brief Resolve every sampled minimum, retaining the distinction between inside and outside.
# @param mean Direct epoch means.
# @param factor Direct joint uncertainty map.
# @param native Original C++ support.
# @param captured Original external support.
# @param count Number of time partitions.
# @param shift Fractional mesh displacement.
# @return Ordered survey rows and the lowest-cost common root.
def search(mean, factor, native, captured, count, shift):
    common = overlap(native, captured)
    period = 2*math.pi/mean[0]
    domain = min(native[0], captured[0])-period, max(native[1], captured[1])+period
    rows, eligible = [], []
    for initial, seed in survey(mean, factor, domain, count, shift):
        result, basis, center = coincidence(mean, factor, seed)
        epoch = result["seconds"]
        in_native = bool(native[0] <= epoch <= native[1])
        in_capture = bool(captured[0] <= epoch <= captured[1])
        result.update(seed_s=seed, initial_cost=initial, native=in_native, captured=in_capture)
        rows.append(result)
        if in_native or in_capture:
            eligible.append((result, basis, center))
    eligible.sort(key=lambda row: row[0]["cost"])
    if (not eligible or not common[0] <= eligible[0][0]["seconds"] <= common[1] or
            any(r[0]["cost"] < eligible[0][0]["cost"]+SEPARATION for r in eligible[1:])):
        raise ValueError("dominant local branch is ambiguous or outside common support")
    return dict(partitions=count, shift=shift, domain_s=domain, roots=rows), eligible[0]


## @brief Integrate the independently located crossing and record all sampled solver times.
# @param mean Original elements.
# @param factor Rotation into two solved and ten integrated coordinates.
# @param center Standard errors at the local coincidence.
# @param epoch Coincidence epoch in seconds.
# @param radius Combined sphere radius in km.
# @param support Intersection of the actual native and recorded intervals.
# @param angle Additional rotation in radians.
# @return Dimensionless local count and conservative sample support including Newton iterates.
def integrate(mean, factor, center, epoch, radius, support, angle):
    boundary = [math.inf, -math.inf]

    ## @brief Observe every queried epoch, including tangency and convergence iterations.
    def bounded(states, seconds):
        real = np.real(seconds)
        boundary[0] = min(boundary[0], float(np.min(real)))
        boundary[1] = max(boundary[1], float(np.max(real)))
        if boundary[0] < support[0] or boundary[1] > support[1]:
            raise ValueError("crossing quadrature leaves common time support")
        return nonlinear.relative(states, seconds)

    rotation = np.eye(12)
    for i in (0, 1):
        rotation[i, i] = rotation[i+5, i+5] = math.cos(angle)
        rotation[i+5, i] = math.sin(angle)
        rotation[i, i+5] = -math.sin(angle)
    basis = factor @ rotation
    start = (rotation.T @ center)[:2]
    nodes, weights = nonlinear.sparse(3)
    results = []
    for group in np.array_split(nodes, math.ceil(len(nodes)/100)):
        fixed = mean + group @ basis[:, 2:].T
        results.extend(nonlinear.crossings(bounded, fixed, basis[:, :2], start, epoch, radius, 4))
    count = math.fsum(weights*results)
    if not math.isfinite(count) or count <= 0.:
        raise ValueError("invalid local count")
    return dict(level=3, order=4, rotation_rad=angle, evaluated_s=boundary, count=count)


## @brief Score one pinned row without changing the original comparison.
# @param row Hash-verified native full result.
# @param entries Matched rawDefault capture.
# @param raw Verified original CDM bytes.
# @return Independent support, covariance roles, orbit surveys and numerical comparisons.
def assess(row, entries, raw):
    inputs = identity(raw, row)
    native = row["native"]["calls"][0]
    engine = native_trace.engine_call(entries, "rawDefault", "returned")
    reported = geometry.correlated_count(native)
    observed = geometry.correlated_count(engine)
    stage = native["stages"][2]
    if (stage["interpretation"] != "single_entry" or stage["code"] != 35 or
            engine["stages"][2]["code"] != 35 or engine["stages"][2]["flags"] != stage["flags"]):
        raise ValueError("unexpected native count interpretation")
    search_window = stage["search"]
    window = search_window["begin_s"], search_window["end_s"]
    mean, factor, radius = nonlinear.model(raw)
    captured, matrices = capture_model(entries, mean, factor, radius)
    support = overlap(window, captured)
    grids = []
    starts = []
    for count, shift in ((3000, 0.), (6000, .5), (12000, 0.)):
        grid, start = search(mean, factor, window, captured, count, shift)
        grids.append(grid)
        starts.append(start)
    root, basis, center = starts[-1]
    matrices["final_relative"] = final_covariance(matrices, root["seconds"])
    surveys = [[r["seconds"] for r in grid["roots"]] for grid in grids]
    if any(len(current) != len(surveys[-1]) or
           not np.allclose(current, surveys[-1], rtol=0., atol=1.e-5) for current in surveys):
        raise ValueError("adjacent-revolution roots changed after grid refinement")
    runs = [integrate(mean, factor @ basis, center, root["seconds"], radius, support, angle)
            for angle in (0., -.05)]
    direct = runs[0]["count"]
    compared = orbital.measure(reported, direct, orbital.TOL[2])
    return dict(sheet_row=row["sheet_row"], id=row["id"], cdm_sha256=row["cdm_sha256"],
                native_s=window, captured_s=captured, common_s=support, radius_m=1000*radius,
                native_interpretation=stage["interpretation"], flags=stage["flags"], quantity="Nc",
                identity=inputs, matrices=matrices, surveys=grids,
                selected=root, local_crossings=runs, native_vs_local=compared,
                octave_vs_local=orbital.measure(observed, direct, orbital.TOL[2]),
                original_native_vs_octave=orbital.measure(reported, observed, orbital.TOL[2]),
                checks=dict(native=compared["within"], cuts=compared["decisions_match"],
                            rotation=orbital.close(runs[1]["count"], direct, nonlinear.STABILITY)))


## @brief Verify all external inputs and run the three preselected correlated controls.
# @param args Original handoff, corpus, engine run and optional capture override.
# @return Private diagnostic including unchanged original status.
def audit(args):
    report, traces, digest = geometry.verified_study(args)
    if report["offset_s"] != 37:
        raise ValueError("unexpected TAI offset")
    rows = []
    for row in report["records"]:
        number = row["sheet_row"]
        if number in geometry.ROWS:
            path = args.fixtures / (row["id"]+".cdm")
            rows.append(assess(row, traces[number][0], compare.reference_bytes(path, row["cdm_sha256"])))
    if tuple(x["sheet_row"] for x in rows) != geometry.ROWS:
        raise ValueError("missing required correlated rows")
    return dict(diagnostic_only=True, numpy=np.__version__, cara_commit=compare.CARA_COMMIT,
                report_sha256=digest, full_comparison_status=report["status"],
                workbook_sha256=report["workbook_sha256"], driver_sha256=report["driver_sha256"],
                relative_tolerance=orbital.TOL[2], stability_tolerance=nonlinear.STABILITY,
                rows=rows, local_checks_passed=all(all(x["checks"].values()) for x in rows))


## @brief Run this optional, CPU-bounded diagnostic.
# @return Zero for passing local checks, one for disagreement, two for invalid or unresolved data, three for missing inputs.
def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for name in ("study", "handoff", "fixtures", "capture"):
        parser.add_argument("--"+name, type=Path, required=name != "capture")
    args = parser.parse_args()
    if np is None:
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
