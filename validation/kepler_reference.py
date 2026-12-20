#!/usr/bin/env python3
## @file kepler_reference.py
# @brief Compare eight native two-body Monte Carlo studies with pinned external assertions.
# @author Watson
"""Run fixed-size Kepler comparisons against local pinned CARA objects without MATLAB."""
import argparse
import json
import math
from pathlib import Path
import re
from statistics import NormalDist
import subprocess
import sys

if __package__:
    from . import compare, generate, plane_inputs, uncertainty_reference
else:
    import compare
    import generate
    import plane_inputs
    import uncertainty_reference


## @brief Relative Git path of the external unit study.
SOURCE = "DistributedMatlab/MonteCarloPc/UnitTests/Pc_MC_Kep2body_parallel_UnitTest.m"


## @brief Extract exactly one input or assertion from each method body.
# @param body External test text with inactive lines removed.
# @param key Name of the scalar.
# @return Finite positive number.
def scalar(body, key):
    match = re.findall(rf"(?m)^\s*{key}\s*=\s*([+.\-0-9Ee]+)\s*;", body)
    if len(match) != 1 or not math.isfinite(float(match[0])) or float(match[0]) <= 0:
        raise ValueError(f"invalid {key}")
    return float(match[0])


## @brief Fix sample sizes and seeds before observing any native trial outcomes.
# @param root Local repository containing the exact pinned objects.
# @return All eight numerical tests and original external comparison criteria.
def cases(root):
    if plane_inputs.git_bytes(root, "rev-parse", "--verify", "HEAD").strip().decode() != compare.CARA_COMMIT:
        raise ValueError("unexpected CARA commit")
    raw = plane_inputs.git_bytes(root, "cat-file", "blob", f"{compare.CARA_COMMIT}:{SOURCE}")
    active = re.sub(r"(?m)^\s*%.*$", "", raw.decode("utf-8-sig"))
    parts = re.split(r"(?m)^\s*function\s+test(\d+)\s*\(", active)
    if parts[1::2] != ["01", "02", "03", "04", "05", "06", "10", "11"]:
        raise ValueError("incomplete Kepler study")
    rows = []
    for name, body in zip(parts[1::2], parts[2::2]):
        paths = re.findall(r"(?m)^\s*(?:FileName|CDMfile)\s*=\s*'\.\./\.\./\.\./"
                           r"(DataFiles/SampleCDMs/\w+\.cdm)'", body)
        compact = "".join(body.split())
        if (len(paths) != 1 or "verifyEqual(actSolution,expSolution,'RelTol',Accuracy)" not in compact
                or "tfc_bins.N=100;" not in compact or "HBR,GM,'k2bpri'," not in compact
                or "conj_bounds_Coppola(1e-16,HBR," not in compact
                or "EstimateRequiredSamples(Pc2D,Accuracy*0.75,MC_Confidence)" not in compact):
            raise ValueError(f"unsupported definition of test{name}")
        # The low-speed case disables the period cap. Both Alfano cases explicitly
        # replace the calculated bounds with a longer symmetric time window.
        cap = "tau0=tau1-LowVelThreshold*OrbitalPeriod;" in compact
        override = "tau0=-1420;" in compact and "tau1=1420;" in compact
        if cap != (name != "06") or override != (name in ("10", "11")):
            raise ValueError(f"unexpected window for test{name}")
        expected = scalar(body, "expSolution")
        rows.append(dict(case="test" + name, file=paths[0], expected=expected,
                         radius_m=scalar(body, "HBR"), confidence=scalar(body, "MC_Confidence"),
                         relative_tolerance=scalar(body, "Accuracy"), mu_m3_s2=scalar(body, "GM"),
                         max_period_fraction=scalar(body, "LowVelThreshold") if cap else None,
                         explicit_window_s=[-1420, 1420] if override else None,
                         trials=max(10000, math.ceil(2000 / expected)), seed=0x53444D4300 + int(name)))
    return rows


## @brief Read a Cartesian state and transform its full RTN covariance to inertial axes.
# @param fields Pinned CDM object fields.
# @return SI position, velocity and symmetric Cartesian covariance.
def inertial(fields):
    if fields["REF_FRAME"] != "EME2000":
        raise ValueError("unsupported reference frame")
    r = [generate.quantity(fields, k, "km", 1000) for k in "XYZ"]
    v = [generate.quantity(fields, k + "_DOT", "km/s", 1000) for k in "XYZ"]
    names = "R T N RDOT TDOT NDOT".split()
    local = [[0.] * 6 for _ in names]
    for i, a in enumerate(names):
        for j in range(i+1):
            unit = ("m**2", "m**2/s", "m**2/s**2")[int(i >= 3) + int(j >= 3)]
            local[i][j] = local[j][i] = generate.quantity(fields, f"C{a}_{names[j]}", unit)
    radial = uncertainty_reference.unit(r)
    normal = uncertainty_reference.unit(uncertainty_reference.cross(r, v))
    axes = [radial, uncertainty_reference.cross(normal, radial), normal]
    c = [[0.] * 6 for _ in names]
    for i in range(6):
        for j in range(i+1):
            c[i][j] = c[j][i] = math.fsum(
                axes[k][i % 3] * local[3*(i//3)+k][3*(j//3)+l] * axes[l][j % 3]
                for k in range(3) for l in range(3))
    return r, v, c


## @brief Accumulate a Cartesian scalar product.
# @param a First vector.
# @param b Second vector.
# @return Dot product.
def dot(a, b):
    return math.fsum(x*y for x, y in zip(a, b))


## @brief Calculate Coppola encounter bounds at tail mass 1e-16 with the published duration cap.
# @param pair Two decoded inertial states and covariances.
# @param row Original hard-body radius, gravity parameter and primary-period fraction.
# @return Bounds relative to nominal TCA in seconds and whether the period cap applied.
def window(pair, row):
    if row["explicit_window_s"]:
        return *row["explicit_window_s"], False
    (r1, v1, a), (r2, v2, b) = pair
    r = [u-w for u, w in zip(r2, r1)]
    v = [u-w for u, w in zip(v2, v1)]
    speed = math.hypot(*v)
    x = uncertainty_reference.unit(v)
    y = uncertainty_reference.unit([u-dot(r, x)*w for u, w in zip(r, x)])
    z = uncertainty_reference.cross(x, y)
    xx, xy, xz, yy, yz, zz = [
        math.fsum(u[i]*(a[i][j]+b[i][j])*w[j] for i in range(3) for j in range(3))
        for u, w in [(x, x), (x, y), (x, z), (y, y), (y, z), (z, z)]]
    det = yy*zz - yz*yz
    if yy <= 0 or det <= 0:
        raise ValueError("singular projected position distribution")
    cy, cz = (xy*zz-xz*yz)/det, (xz*yy-xy*yz)/det
    shift = cy*dot(y, r) + cz*dot(z, r)
    margin = -NormalDist().inv_cdf(5e-17) * math.sqrt(max(0., xx-cy*xy-cz*xz))
    low = (shift-row["radius_m"]*math.hypot(1., cy, cz)-margin)/speed
    high = (shift+row["radius_m"]*math.hypot(cy, cz)+margin)/speed
    if row["max_period_fraction"] is None:
        return low, high, False
    mu = row["mu_m3_s2"]
    major = 1/(2/math.hypot(*r1)-dot(v1, v1)/mu)
    span = row["max_period_fraction"] * 2*math.pi * math.sqrt(major**3/mu)
    if high-low > span:
        end = span*high/(high-low)
        return end-span, end, True
    return low, high, False


## @brief Replay one fixed sample and validate all reported totals and confidence limits.
# @param root Repository of pinned objects.
# @param driver Compiled Kepler reference executable.
# @param row Mutable case report with the predetermined run parameters.
def run(root, driver, row):
    pair = [inertial(fields) for fields in uncertainty_reference.bodies(root, row["file"])]
    low, high, capped = window(pair, row)
    row.update(begin_s=low, end_s=high, period_capped=capped)
    values = [row["seed"], row["trials"], row["confidence"], row["mu_m3_s2"], row["radius_m"],
              low, high]
    for r, v, c in pair:
        values.extend(r + v + [c[i][j] for i in range(6) for j in range(i+1)])
    result = subprocess.run([driver], input=" ".join(map(str, values)) + "\n",
                            capture_output=True, text=True, check=False)
    if result.returncode:
        raise ValueError(f"driver exit {result.returncode} {result.stderr.strip()}")
    tokens = result.stdout.split()
    if len(tokens) != 107:
        raise ValueError("missing first-entry histogram or scalar results")
    n, hits, initial, clipped = map(int, tokens[:4])
    pc, lower, upper = map(float, tokens[4:7])
    bins = list(map(int, tokens[7:]))
    if (n != row["trials"] or hits < 0 or initial < 0 or hits + initial > n
            or not 0 <= clipped <= 12 or min(bins) < 0 or sum(bins) != hits
            or pc != hits/n or not 0 <= lower <= pc <= upper <= 1):
        raise ValueError("invalid native result")
    expected = row["expected"]
    error = abs(pc-expected)/expected
    row.update(hits=hits, initial_overlaps=initial, negative_eigenvalues_clipped=clipped,
               probability=pc, central_interval=[lower, upper], first_entry_bins=bins,
               reference_in_interval=lower <= expected <= upper,
               relative_error=error, passed=error <= row["relative_tolerance"])


## @brief Record all cases with the original relative tolerance and separate sampling uncertainty.
# @return Zero for a complete pass, one for numerical differences, two for missing data or failed trials.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("driver", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        rows = cases(args.root)
        failed = False
        for row in rows:
            try:
                run(args.root, args.driver.resolve(strict=True), row)
                print(f"{row['case']} {row['hits']}/{row['trials']} "
                      f"Pc={row['probability']:.9g} expected={row['expected']:.9g} "
                      f"relative error={row['relative_error']:.3%} "
                      f"{'PASS' if row['passed'] else 'FAIL'}", flush=True)
            except (ArithmeticError, ValueError, KeyError, OSError, compare.ReferenceUnavailable) as exc:
                failed = True
                row.update(passed=False, error=str(exc))
                print(f"{row['case']} failed {exc}", file=sys.stderr, flush=True)
        report = dict(commit=compare.CARA_COMMIT, source=SOURCE,
                      source_sizing="EstimateRequiredSamples(Pc2D, Accuracy*0.75, MC_Confidence) "
                                    "bounded to [100, 1e10], worker-dependent batches",
                      native_sizing="Fixed max(10000, ceil(2000/expected)), seed 0x53444D4300 + case number",
                      observable="First entries after window start, excluding initial overlaps",
                      model="Equinoctial two-body, independent objects, negative element eigenvalues clipped to zero",
                      confidence_method="Equal-tail Clopper-Pearson, per case",
                      acceptance="Published relative tolerance on the point estimate",
                      passed=sum(row["passed"] for row in rows), rows=rows)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(f"{report['passed']}/{len(rows)} passed")
        return 2 if failed else int(report["passed"] != len(rows))
    except (ValueError, KeyError, OSError, compare.ReferenceUnavailable) as exc:
        print(exc, file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
