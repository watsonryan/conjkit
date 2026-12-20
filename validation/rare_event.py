## @file rare_event.py
# @brief Estimate row 45 contact probability independently of the native SDMC worker.
# @author Watson
"""Fixed-budget importance sampling diagnostic. Never rescore or resume the stopped study."""
import argparse
import json
import math
from pathlib import Path
from statistics import NormalDist
import sys

if __package__:
    from . import compare, generate, hall_nonlinear as orbit, parity_141560e as parity
else:
    import compare
    import generate
    import hall_nonlinear as orbit
    import parity_141560e as parity

## @brief Optional validation dependency shared with the Python Kepler map.
np = orbit.np
## @brief Equal fixed batches per independent experiment.
BATCHES, SIZE = 32, 2048
## @brief First of four distinct PCG64 seeds.
SEED = 0x434B4500
## @brief Probability of sampling from the unmodified target distribution.
DEFENSIVE = .05
## @brief Original row 45 closed interval in the stopped 96d61b5 summary, seconds from TCA.
WINDOW = (-67.21892927706858, 112.78107072293142)
## @brief Source of the frozen interval and original native count.
SUMMARY = "303c283be6de144cca11c3b5b05772557a22ac5a5d89877e5feab593042fa749"


## @brief Read the exact row 45 source and factor the two independent RTN distributions.
# @param fixtures Directory of original provider messages.
# @return Mean elements, map from standard normals and radius in km.
def model(fixtures):
    row = parity.roster()[45]
    data = compare.reference_bytes(fixtures / (row["message"] + ".cdm"), row["cdm"])
    radius = generate.decode(row["message"], data)[0] / 1000
    objects = []
    for line in data.decode("utf-8-sig").splitlines():
        name, sep, value = line.partition("=")
        if name.strip() == "OBJECT":
            objects.append({})
        if objects and sep:
            objects[-1][name.strip()] = value.strip()
    mean, factor = np.zeros(12), np.zeros((12, 12))
    for start, obj in zip((0, 6), objects):
        indices = slice(start, start+6)
        state, jacobian, covariance, _ = orbit.object_model(obj)
        mean[indices] = state
        factor[indices, indices] = jacobian @ np.linalg.cholesky(covariance)
    return mean, factor, radius


## @brief Resolve a hit anywhere in a closed window under near-circular Kepler motion.
# @param states Paired epoch equinoctial elements in rows.
# @param radius Hard-body radius in km.
# @param window Closed interval in seconds.
# @return One Boolean per pair. Fail the entire experiment on any unresolved contact.
def contact(states, radius, window):
    lo, hi = window
    mid, half = (lo+hi)/2, (hi-lo)/2
    step, guard = 1e-16, 1e-9  # Complex time increment in seconds and distance guard in km.
    if not (lo <= hi and guard < radius and np.isfinite([lo, hi, radius]).all()):
        raise ValueError("invalid window or radius below numerical resolution")
    pair = states.reshape(-1, 2, 6)
    peri = (orbit.MU / pair[:, :, 0]**2)**(1/3) * (1 - np.hypot(pair[:, :, 1], pair[:, :, 2]))
    acceleration = np.sum(orbit.MU / peri**2, axis=1)
    t = np.full(len(states), mid)
    for i in range(8):
        rv = orbit.relative(states, t + 1j*step)
        r, v = rv.real, rv.imag/step
        d2, v2 = np.sum(r*r, axis=1), np.sum(v*v, axis=1)
        if i == 0:
            # Lower bound on d²(|r|²/2)/dt² throughout the whole interval.
            distance = np.sqrt(d2) + half*(np.sqrt(v2) + .5*half*acceleration)
            speed = np.maximum(0., np.sqrt(v2) - half*acceleration)
            curvature = speed**2 - acceleration*distance
            if not np.all(curvature > 0.):
                raise ValueError("cannot certify convexity on this window")
        slope = np.sum(r*v, axis=1)
        boundary = ((t == lo) & (slope >= 0)) | ((t == hi) & (slope <= 0))
        # Minimize the lower bounding quadratic, respecting a resolved endpoint minimum.
        lower = d2 - np.where(boundary, 0., slope**2 / curvature)
        hit = d2 < (radius-guard)**2
        if np.all(hit | (lower > (radius+guard)**2)):
            return hit
        t = np.clip(t - slope/v2, lo, hi)
    raise ValueError("unresolved minimum or grazing contact")


## @brief Evaluate target density divided by the full proposal density in two coordinates.
# @param z Samples in rotated standard coordinates.
# @param center Local proposal mean.
# @param sigma Local proposal standard deviations.
# @return Positive likelihood ratios bounded by the inverse defensive fraction.
def weights(z, center, sigma):
    scaled = (z-center)/sigma
    log_ratio = .5*np.sum(z*z - scaled*scaled, axis=1) - np.log(sigma).sum()
    return np.exp(-np.logaddexp(math.log(DEFENSIVE), math.log1p(-DEFENSIVE)+log_ratio))


## @brief Estimate uncertainty using independent weighted draws, including zeros.
# @param terms A rectangular array of batch contributions, one entry per draw.
# @return Mean, sampling uncertainty and concentration diagnostics.
def moments(terms):
    if (not np.all((terms >= 0.) & (terms <= 1/DEFENSIVE)) or
            not terms.sum() > 0. or min(terms.shape) < 2):
        raise ValueError("invalid or empty importance sample")
    estimate = float(terms.mean())
    se = float(terms.std(ddof=1)) / math.sqrt(terms.size)
    batch_se = float(terms.mean(axis=1).std(ddof=1)) / math.sqrt(len(terms))
    delta = NormalDist().inv_cdf(.975)*se
    return dict(draws=terms.size, proposal_hits=int(np.count_nonzero(terms)),
                estimate=estimate, standard_error=se, batch_standard_error=batch_se,
                approximate_95=[estimate-delta, estimate+delta],
                event_ess=float(terms.sum()**2 / np.sum(terms**2)),
                max_event_share=float(terms.max()/terms.sum()))


## @brief Draw from a defensive Gaussian mixture, conditioning only its first two coordinates.
# @param event Vectorized Boolean function on twelve standard coordinates.
# @param center Two-dimensional local mean.
# @param sigma Two-dimensional local standard deviations.
# @param seed Independent PCG64 seed.
# @return Weighted estimate and proposal diagnostics for the fixed budget.
def sample(event, center, sigma, seed):
    rng = np.random.Generator(np.random.PCG64(seed))
    terms = np.empty((BATCHES, SIZE))
    weight_sum = 0.
    for batch in terms:
        z = rng.standard_normal((SIZE, 12))
        local = rng.random(SIZE) >= DEFENSIVE
        z[local, :2] = center + sigma*z[local, :2]
        ratio = weights(z[:, :2], center, sigma)
        hits = event(z)
        if (hits.shape != (SIZE,) or hits.dtype != np.bool_ or
                not np.all((ratio > 0.) & (ratio <= 1/DEFENSIVE))):
            raise ValueError("invalid event flags or weights")
        batch[:] = ratio * hits
        weight_sum += float(ratio.sum())
    return dict(seed=seed, mean_weight=weight_sum/terms.size, **moments(terms))


## @brief Calibrate centered and displaced proposals against two exact Gaussian probabilities.
# @return Diagnostic estimates and separate five-standard-error controls.
def controls():
    radius = .00055
    offset, widths = np.array([-3., 2.]), np.array([.0007, .45])
    normal = NormalDist()
    rectangle = math.prod(normal.cdf(m+w) - normal.cdf(m-w) for m, w in zip(offset, widths))
    cases = [
        ("rayleigh_disk", np.zeros(2), np.full(2, radius), -math.expm1(-.5*radius**2),
         lambda z: np.sum(z[:, :2]**2, axis=1) <= radius**2),
        ("shifted_rectangle", offset, widths, rectangle,
         lambda z: np.all(abs(z[:, :2]-offset) <= widths, axis=1))]
    results = []
    for i, (name, center, span, exact, event) in enumerate(cases):
        result = sample(event, center, .6*span, SEED+i)
        residual = abs(result["estimate"] - exact)
        results.append(dict(name=name, exact=exact, **result,
                            within_five_se=residual <= 5*result["standard_error"]))
    return results


## @brief Run the two predeclared proposals on the same model using separate random draws.
# @param fixtures Directory of original provider messages.
# @return Both estimates, local quadrature checks and the unchanged historical observation.
def investigate(fixtures):
    mean, factor, radius = model(fixtures)
    time, center, transform, _ = orbit.locate(mean, factor)
    _, derivative = orbit.evaluate(orbit.relative, (mean + transform@center)[None, :],
                                   time, transform[:, :2])
    velocity = derivative[0, :, 2]
    plane = np.linalg.svd(velocity[None, :])[2][1:]
    singular = np.linalg.svd(plane @ derivative[0, :, :2], compute_uv=False)
    if not (WINDOW[0] <= time <= WINDOW[1] and singular.min() > 0):
        raise ValueError("invalid local coincidence")

    ## @brief Apply the full nonlinear orbit and finite contact window at each proposal draw.
    # @param z Rows of rotated standardized errors.
    # @return Indicators for any overlap.
    def event(z):
        return contact(mean + z @ transform.T, radius, WINDOW)

    runs = [dict(scale=scale, **sample(event, center[:2], scale*radius/singular, SEED+i))
            for i, scale in enumerate((.6, 1.), 2)]
    checks = [orbit.integral(mean, transform, time, center, radius, level, 6, 0.)
              for level in (1, 2)]
    row = parity.roster()[45]
    return dict(row=45, cdm_sha256=row["cdm"], roster_sha256=parity.PIN,
                historical=dict(summary_sha256=SUMMARY, native_counts=[2205, int(row["planned"])],
                                archived_counts=[int(row["archived_hits"]), int(row["archived_trials"])],
                                contains=False),
                model="Independent Gaussian equinoctial errors and two-body motion",
                event="Any contact including initial occupancy", window_s=WINDOW,
                radius_m=radius*1000, mu_km3_s2=orbit.MU, coincidence_s=time,
                proposal_center=center[:2].tolist(), singular_values_km=singular.tolist(),
                primary=runs[0], sensitivity=runs[1], local_crossing_integrals=checks,
                limits="Sampling error can miss distant modes. Local integrals omit the time cut. "
                       "The archived sampling history and window are unknown.")


## @brief Print a separate JSON diagnostic without starting a native worker.
# @return Zero for successful execution with passing controls, independent of historical status.
def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--controls-only", action="store_true")
    source.add_argument("--fixtures", type=Path)
    args = parser.parse_args()
    if np is None:
        print("NumPy is required for this diagnostic", file=sys.stderr)
        return 3
    try:
        calibration = controls()
        passed = all(case["within_five_se"] for case in calibration)
        report = dict(study="conjkit.sdmc.rare-event/v1", diagnostic_only=True,
                      numpy=np.__version__, generator="PCG64", batches=BATCHES, batch_size=SIZE,
                      stopping="Fixed counts per run. Abort on invalid or unresolved draws.",
                      defensive_fraction=DEFENSIVE, controls=calibration, controls_passed=passed,
                      uncertainty="Normal approximation for independent weighted samples",
                      row45=investigate(args.fixtures) if passed and args.fixtures else None)
        print(json.dumps(report, indent=2, allow_nan=False))
    except compare.ReferenceUnavailable as exc:
        print(exc, file=sys.stderr)
        return 3
    except (OSError, KeyError, ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
        parser.error(str(exc))
    return int(not passed)


if __name__ == "__main__":
    raise SystemExit(main())
