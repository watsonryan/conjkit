#!/usr/bin/env python3
## @file hall_nonlinear.py
# @brief Integrate nonlinear Kepler crossings directly from the three pinned correlated CDMs.
# @author Watson
"""Compare Hall counts to direct crossing integrals on the dominant branch of rows 52–54.

Assume a joint Gaussian in epoch equinoctial elements. Change variables from two
standardized errors and time to the three components of relative position. This
locally resolves the sphere constraint without approximating the propagated
distribution by a Gaussian. The diagnostic tests one branch per encounter.
It cannot exclude distant roots, certify integration error or validate the CDMs.
"""
import argparse
import itertools
import json
import math
from pathlib import Path
import sys

try:
    import numpy as np
except ImportError:
    ## @brief Allow the script to report a missing optional dependency explicitly.
    np = None

if __package__:
    from . import capture, compare, generate, hall_geometry, native_trace, orbital, release
else:
    import capture
    import compare
    import generate
    import hall_geometry
    import native_trace
    import orbital
    import release

## @brief Earth gravitational parameter in cubic kilometers per square second.
MU = 398600.4418
## @brief Maximum infinity norm of a solved position residual in km.
RESIDUAL = 5e-11
## @brief Relative consistency requirement on numerical refinements and the coordinate rotation.
STABILITY = 1e-5


## @brief Recover epoch equinoctial means and allow a simultaneous infinitesimal perturbation.
# @param state Cartesian position and velocity in km and km/s, optionally complex.
# @return Mean motion, two eccentricity and two tilt components, and mean longitude.
def elements(state):
    r, v = state[:3], state[3:]
    normal = np.cross(r, v)
    normal /= np.sqrt(normal @ normal)
    x, y = normal[0]/(1+normal[2]), -normal[1]/(1+normal[2])
    frame = np.eye(3)[:2] - np.outer([x, -y], [x, -y, 1]) * (2/(1+x*x+y*y))
    length = np.sqrt(r @ r)
    f, g = frame @ (np.cross(v, np.cross(r, v))/MU - r/length)
    axis = 1/(2/length - v@v/MU)
    motion = np.sqrt(MU/axis**3)
    # Invert the linear map from the cosine and sine of eccentric longitude to position.
    b = np.array([g, -f])
    c, s = np.linalg.solve(np.eye(2) - np.outer(b, b)/(1+np.sqrt(1-f*f-g*g)),
                           frame@r/axis + np.array([f, g]))
    longitude = np.arctan2(s.real, c.real) - f*s + g*c
    if np.iscomplexobj(state):
        longitude += 1j*(c.real*s.imag - s.real*c.imag)
    return np.array([motion, f, g, x, y, longitude])


## @brief Map one hash-verified CDM object from the RTN frame into element space.
# @param obj Object fields including all 21 covariance entries and both response vectors.
# @return Mean, RTN-to-element derivative, RTN covariance and one-sigma response.
def object_model(obj):
    state = np.array([generate.quantity(obj, name, "km" if len(name) == 1 else "km/s")
                      for name in "X Y Z X_DOT Y_DOT Z_DOT".split()])
    names = "R T N RDOT TDOT NDOT".split()
    units = ("m**2", "m**2/s", "m**2/s**2")
    covariance = np.empty((6, 6))
    for i, first in enumerate(names):
        for j, second in enumerate(names[:i+1]):
            value = generate.quantity(obj, "C" + first + "_" + second, units[i//3+j//3])
            covariance[i, j] = covariance[j, i] = value * 1e-6
    driver = []
    for part, unit in (("Pos", "[m]"), ("Vel", "[m/sec]")):
        tokens = obj["COMMENT DCP Sensitivity Vector RTN " + part].split()
        if len(tokens) != 4 or tokens[-1] != unit:
            raise ValueError("unexpected sensitivity vector")
        driver.extend(map(float, tokens[:3]))
    sigma = float(obj["COMMENT DCP Density Forecast Uncertainty"])
    if not (sigma > 0 and np.isfinite([sigma, *driver]).all()):
        raise ValueError("invalid density response")
    radial = state[:3] / np.linalg.norm(state[:3])
    normal = np.cross(state[:3], state[3:])
    normal /= np.linalg.norm(normal)
    rotation = np.column_stack([radial, np.cross(normal, radial), normal])
    step = 1e-16
    derivative = np.column_stack([elements(state + 1j*step*axis).imag / step
                                  for axis in np.kron(np.eye(2), rotation).T])
    return elements(state), derivative, covariance, np.array(driver)*(sigma/1000)


## @brief Decode both correlated objects directly from original fixture bytes.
# @param data Hash-verified KVN fixture.
# @return Concatenated mean, map from 12 independent standard normals and sphere radius in km.
def model(data):
    objects = []
    radius = None
    for line in data.decode("utf-8-sig").splitlines():
        name, sep, value = line.partition("=")
        name = name.strip()
        if not sep:
            continue
        if name == "COMMENT HBR":
            radius = generate.quantity({name: value}, name, "m")/1000
        if name == "OBJECT":
            objects.append({})
        if objects:
            objects[-1][name] = value.strip()
    if radius != .002 or len(objects) != 2:
        raise ValueError("expected a pinned 2 m encounter")
    p, a, primary, gp = object_model(objects[0])
    s, b, secondary, gs = object_model(objects[1])
    cross = np.outer(gp, gs)
    factor = np.linalg.cholesky(np.block([[primary, cross], [cross.T, secondary]]))
    return np.r_[p, s], np.vstack([a @ factor[:6], b @ factor[6:]]), radius


## @brief Solve near-circular Kepler motion in batches with optional complex perturbations.
# @param states Rows of epoch equinoctial elements.
# @param seconds One time or one elapsed time per row.
# @return Cartesian positions in km.
def position(states, seconds):
    n, f, g, x, y, longitude = states.T
    if np.any(n.real <= 0.) or np.any(f.real**2 + g.real**2 >= .01**2):
        raise ValueError("expected near-circular bound orbits")
    mean = longitude + n*seconds
    angle = mean
    for _ in range(3):
        s, c = np.sin(angle), np.cos(angle)
        angle = angle - ((angle-mean) - f*s + g*c)/(1-f*c-g*s)
    s, c = np.sin(angle), np.cos(angle)
    axis = (MU/n**2)**(1/3)
    shift = (f*s-g*c)/(1 + np.sqrt(1-f*f-g*g))
    first, second = axis*(c-f+g*shift), axis*(s-g-f*shift)
    vertical = 2*(x*first-y*second)/(1+x*x+y*y)
    return np.column_stack([first-x*vertical, second+y*vertical, -vertical])


## @brief Propagate both objects at the same set of times.
# @param states Paired equinoctial elements in rows.
# @param seconds Seconds since the CDM encounter epoch.
# @return Secondary minus primary position in km.
def relative(states, seconds):
    return position(states[:, 6:], seconds) - position(states[:, :6], seconds)


## @brief Differentiate the position map along selected Gaussian directions and in time.
# @param orbit Relative position callable.
# @param states Rows of perturbed elements.
# @param times Elapsed seconds.
# @param directions Columns mapping independent errors to element changes.
# @return Positions and Jacobians with relative velocity in the final column.
def evaluate(orbit, states, times, directions):
    step = 1e-16
    partials = [orbit(states + 1j*step*d, times).imag / step for d in directions.T]
    trial = orbit(states, times + 1j*step)
    return trial.real, np.stack(partials + [trial.imag/step], axis=2)


## @brief Find a local coincidence and orient the two solved Gaussian coordinates.
# @param mean Mean epoch elements from the CDM.
# @param factor Joint error map from 12 standard normal coordinates.
# @return Local epoch, standardized center, rotated factor and the ranked survey minima.
def locate(mean, factor):
    times = np.linspace(-math.pi/mean[0], math.pi/mean[0], 501)
    r, derivative = evaluate(relative, np.tile(mean, (len(times), 1)), times, factor)
    j = derivative[:, :, :-1]
    dual = np.linalg.solve(j @ j.transpose(0, 2, 1), r[:, :, None])[:, :, 0]
    cost = np.sum(dual*r, axis=1)
    indices = np.flatnonzero((cost[1:-1] < cost[:-2]) & (cost[1:-1] < cost[2:])) + 1
    if (not np.isfinite(cost).all() or cost.argmin() not in indices or
            np.sum(cost[indices] < cost.min() + 60.) != 1):
        raise ValueError("unable to isolate one dominant survey minimum")
    minima = sorted((float(cost[i]), float(times[i])) for i in indices)
    time = minima[0][1]
    errors = np.zeros(12)
    # Free the epoch by projecting out the velocity, then minimize the error norm.
    for _ in range(16):
        offset, jac = evaluate(relative, (mean + factor@errors)[None, :], time, factor)
        position_map, velocity = jac[0, :, :-1], jac[0, :, -1]
        plane = np.linalg.svd(velocity.reshape(1, 3))[2][1:]
        projected = plane @ position_map
        trial = np.linalg.lstsq(projected, projected@errors - plane@offset[0], rcond=None)[0]
        if np.max(abs(offset)) < RESIDUAL and np.linalg.norm(trial-errors) < 1e-8:
            rotation = np.linalg.svd(projected)[2]
            return time, rotation@trial, factor@rotation.T, minima
        time -= (velocity@(offset[0] + position_map@(trial-errors))) / (velocity@velocity)
        errors = trial
    raise ValueError("unresolved nonlinear coincidence")


## @brief Form a ten-dimensional Smolyak rule from normalized odd Gauss-Hermite rules.
# @param level Sparse quadrature level.
# @return Standard normal samples and signed expectation weights.
def sparse(level):
    ## @brief Enumerate nonnegative index tuples with fixed sum.
    # @param total Remaining level budget.
    # @param dims Remaining dimensions.
    # @return Generator of indices.
    def indices(total, dims):
        if dims == 1:
            yield (total,)
        else:
            for i in range(total+1):
                for rest in indices(total-i, dims-1):
                    yield (i,) + rest

    rules = []
    for order in range(1, 2*level+2, 2):
        nodes, weights = np.polynomial.hermite_e.hermegauss(order)
        rules.append(list(zip(nodes, weights/math.sqrt(2*math.pi))))
    points = {}
    for k in range(level+1):
        scale = (-1)**k * math.comb(9, k)
        for orders in indices(level-k, 10):
            for point in itertools.product(*(rules[i] for i in orders)):
                x, w = zip(*point)
                points[x] = points.get(x, 0.) + scale*math.prod(w)
    return np.array(list(points.keys())), np.array(list(points.values()))


## @brief Solve relative position constraints in two independent coordinates and elapsed time.
# @param orbit Relative position callable.
# @param fixed Epoch state before applying the two solved directions.
# @param directions Two columns mapping the unknowns into element space.
# @param guess Initial rows of two errors and time.
# @param target Target relative positions in km.
# @return Solved rows and the corresponding three-by-three Jacobians.
def solve(orbit, fixed, directions, guess, target):
    for _ in range(9):
        states = fixed + guess[:, :2]@directions.T
        position_km, jac = evaluate(orbit, states, guess[:, 2], directions)
        delta = position_km-target
        if np.max(abs(delta)) < RESIDUAL:
            determinant = np.linalg.det(jac)
            if (not np.isfinite(determinant).all() or np.any(determinant == 0.) or
                    np.any(np.signbit(determinant) != np.signbit(determinant[0]))):
                raise ValueError("singular or folded local crossing map")
            return guess, jac
        guess = guess - np.linalg.solve(jac, delta[:, :, None])[:, :, 0]
    raise ValueError("unresolved nonlinear sphere crossing")


## @brief Integrate the inward surface at each fixed draw of the ten remaining coordinates.
# @param orbit Relative position callable.
# @param fixed Epoch states including the fixed errors.
# @param directions Two solved independent standard normal directions.
# @param start Initial guess of the two standardized errors.
# @param time Initial guess of elapsed time.
# @param radius Combined radius in km.
# @param order Gauss-Legendre polar order with twice as many azimuths.
# @return Expected crossings conditional on each row of fixed errors.
def crossings(orbit, fixed, directions, start, time, radius, order):
    n = len(fixed)
    guess = np.tile(np.r_[start, time], (n, 1))
    center, jac = solve(orbit, fixed, directions, guess, 0.)
    velocity = jac[:, :, 2]
    axis = velocity / np.linalg.norm(velocity, axis=1)[:, None]
    tangent = np.cross(axis, np.eye(3)[np.argmin(abs(axis), axis=1)])
    tangent /= np.linalg.norm(tangent, axis=1)[:, None]
    angle = np.arange(2*order)*math.pi/order
    ring = (np.cos(angle)[:, None]*tangent[:, None] +
            np.sin(angle)[:, None]*np.cross(axis, tangent)[:, None])

    ## @brief Solve all sphere constraints starting with the zero-separation tangent prediction.
    # @param normals Outward normals in rows grouped by Gaussian node.
    # @return Roots, Jacobians and outward normals flattened across the angular nodes.
    def sphere(normals):
        size = normals.shape[1]
        delta = np.linalg.solve(jac, radius*normals.transpose(0, 2, 1)).transpose(0, 2, 1)
        initial = (center[:, None]+delta).reshape(-1, 3)
        normal = normals.reshape(-1, 3)
        roots, derivative = solve(orbit, np.repeat(fixed, size, axis=0), directions, initial,
                                  radius*normal)
        if np.any(np.signbit(np.linalg.det(derivative)) != np.signbit(np.linalg.det(jac[0]))):
            raise ValueError("local crossing changed orientation")
        return roots, derivative, normal

    # The velocity at the sphere can differ from its value at coincidence.
    # Solve for the polar cosine where the inward normal component vanishes.
    edge = np.zeros(ring.shape[:2])
    for _ in range(10):
        boundary = ring*np.sqrt(1-edge**2)[:, :, None] - axis[:, None]*edge[:, :, None]
        _, derivative, _ = sphere(boundary)
        motion = derivative[:, :, 2].reshape(ring.shape)
        side = np.sum(motion*ring, axis=2)
        forward = np.sum(motion*axis[:, None], axis=2)
        if np.any(forward <= 0.):
            raise ValueError("unsupported reversal on the local branch")
        updated = side/np.hypot(forward, side)
        if np.max(abs(updated-edge)) < 1e-10:
            break
        edge = updated
    else:
        raise ValueError("unresolved tangency curve")

    nodes, weights = np.polynomial.legendre.leggauss(order)
    scale = .5*(1-edge[:, :, None])
    cosine = 1-scale*(1-nodes)
    normals = (ring[:, :, None]*np.sqrt(1-cosine**2)[:, :, :, None] -
               axis[:, None, None]*cosine[:, :, :, None])
    roots, derivative, normal = sphere(normals.reshape(n, -1, 3))
    inward = -np.sum(derivative[:, :, 2]*normal, axis=1)
    if np.any(inward <= 0.):
        raise ValueError("unexpected outward node")
    gaussian = np.exp(-.5*np.sum(roots[:, :2]**2, axis=1))/(2*math.pi)
    flux = gaussian * inward * radius**2 / abs(np.linalg.det(derivative))
    return (math.pi/order) * np.sum(flux.reshape(cosine.shape)*scale*weights, axis=(1, 2))


## @brief Integrate the local nonlinear branch under one choice of coordinates and quadrature.
# @param mean Joint epoch elements.
# @param factor Joint uncertainty map with solved directions in the first two columns.
# @param time Time of local coincidence.
# @param center Twelve standardized coordinates of that coincidence.
# @param radius Hard-body radius in km.
# @param level Smolyak level for the fixed ten coordinates.
# @param order Angular quadrature order.
# @param rotation Rotation in radians mixing solved and integrated error coordinates.
# @return Positive expected crossing count and work settings.
def integral(mean, factor, time, center, radius, level, order, rotation):
    basis = np.eye(12)
    for i in (0, 1):
        basis[i, i] = basis[i+2, i+2] = math.cos(rotation)
        basis[i+2, i] = math.sin(rotation)
        basis[i, i+2] = -math.sin(rotation)
    transform = factor @ basis
    start = (basis.T @ center)[:2]
    nodes, weights = sparse(level)
    counts = []
    for subset in np.array_split(nodes, math.ceil(len(nodes)/100)):
        fixed = mean + subset @ transform[:, 2:].T
        counts.extend(crossings(relative, fixed, transform[:, :2], start, time, radius, order))
    count = math.fsum(weights*counts)
    if not math.isfinite(count) or count <= 0.:
        raise ValueError("invalid nonlinear integral")
    return dict(level=level, nodes=len(nodes), order=order, rotation_rad=rotation, count=count)


## @brief Evaluate numerical stability and retain all three pairwise comparison results.
# @param native_call Selected correlated native call.
# @param octave_call Selected correlated engine call.
# @param runs Counts in increasing order of the predeclared checks with the final estimate last.
# @return Native and engine scores, original comparison and independent pass flags.
def comparisons(native_call, octave_call, runs):
    if len(runs) != 4:
        raise ValueError("expected four nonlinear calculations")
    reference = runs[-1]["count"]
    native = hall_geometry.correlated_count(native_call)
    octave = hall_geometry.correlated_count(octave_call)
    actual = orbital.measure(native, reference, orbital.TOL[2])
    checks = dict(native=actual["within"], decisions=actual["decisions_match"])
    for name, run in zip(("sparse", "angular", "rotation"), runs):
        run["relative_to_final"] = run["count"]/reference - 1.
        checks[name] = orbital.close(run["count"], reference, STABILITY)
    return dict(native=native, octave=octave, nonlinear=reference, native_vs_nonlinear=actual,
                octave_vs_nonlinear=orbital.measure(octave, reference, orbital.TOL[2]),
                native_vs_octave=orbital.measure(native, octave, orbital.TOL[2]), checks=checks)


## @brief Compare separate quadratures and retain both candidate-to-integral measurements.
# @param row Verified C++ study row.
# @param entries Verified Octave trace fields.
# @param raw Original CDM bytes.
# @return Evidence for the nonlinear branch, including the original comparison outcome.
def assess(row, entries, raw):
    mean, factor, radius = model(raw)
    time, center, transform, minima = locate(mean, factor)
    runs = [integral(mean, transform, time, center, radius, *settings)
            for settings in ((3, 4, 0.), (3, 6, 0.), (3, 4, .05), (4, 4, 0.))]
    octave = native_trace.engine_call(entries, "rawDefault", "returned")
    return dict(sheet_row=row["sheet_row"], id=row["id"], cdm_sha256=row["cdm_sha256"],
                survey_minima=[dict(cost=c, seconds=t) for c, t in minima],
                coincidence_s=time, coincidence_cost=float(center@center), runs=runs,
                **comparisons(row["native"]["calls"][0], octave, runs))


## @brief Verify the complete original study before examining its three correlated 3D rows.
# @param args Fixture, handoff, study and optional original full capture paths.
# @return Local diagnostic status alongside the unchanged original full comparison.
def audit(args):
    report, traces, digest = hall_geometry.verified_study(args)
    rows = []
    for row in report["records"]:
        number = row["sheet_row"]
        if number in hall_geometry.ROWS:
            path = args.fixtures / (row["id"] + ".cdm")
            rows.append(assess(row, traces[number][0], compare.reference_bytes(path, row["cdm_sha256"])))
    if tuple(r["sheet_row"] for r in rows) != (52, 53, 54):
        raise ValueError("incorrect nonlinear diagnostic rows")
    return dict(diagnostic_only=True, numpy=np.__version__, cara_commit=compare.CARA_COMMIT,
                report_sha256=digest, full_comparison_status=report["status"],
                relative_tolerance=orbital.TOL[2], stability_tolerance=STABILITY,
                residual_limit_km=RESIDUAL, rows=rows,
                nonlinear_checks_passed=all(all(row["checks"].values()) for row in rows))


## @brief Print the optional local diagnostic as JSON.
# @return Zero for local agreement, one for disagreement, two for invalid inputs, three for missing data.
def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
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
    return int(not result["nonlinear_checks_passed"])


if __name__ == "__main__":
    raise SystemExit(main())
