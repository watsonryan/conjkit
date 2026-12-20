#!/usr/bin/env python3
## @file geometry_reference.py
# @brief Audit the pinned PcCircleWithConjData cases and independently solve their geometry.
# @author Watson
"""Compare the native diagnostics with CARA assertions and an independent decimal calculation."""
import argparse
from decimal import Decimal as D, localcontext
import json
import math
from pathlib import Path
import re
import subprocess
import sys

if __package__:
    from . import compare, plane_inputs, plane_reference
else:
    import compare
    import plane_inputs
    import plane_reference


## @brief Native response columns, in driver order.
FIELDS = ("Pc", "IsPosDef", "IsRemediated", "SemiMajorAxis", "SemiMinorAxis", "ClockAngle",
          "HBR", "MissDistance", "x1Sigma", "RadialSigma", "InTrackSigma", "CrossTrackSigma",
          "CondNumPrimary", "CondNumSecondary", "CondNumCombined", "CondNumProjected",
          "RelativePhaseAngle")
## @brief Quantities verified without tolerance in both the scalar and vectorized tests.
EXACT = ("IsPosDef", "IsRemediated", "HBR")
## @brief Relative tolerance for the independent reference, with zero absolute tolerance.
INDEPENDENT_TOLERANCE = 1e-12


## @brief Decode both unique fixtures and check every scalar and vectorized assertion.
# @param root Local object database at the pinned CARA commit.
# @return Ordered pairs of states and expectations, common radius and relative tolerance.
def fixtures(root):
    revision = plane_inputs.git_bytes(root, "rev-parse", "--verify", "HEAD")
    if revision.strip() != compare.CARA_COMMIT.encode():
        raise ValueError("checkout does not match pinned CARA commit")
    data, tests = plane_reference.source(root, "PcCircleWithConjData")
    if set(tests) != {"testExtraOutputsSingly", "testExtraOutputsVectorized"}:
        raise ValueError("unexpected geometry test inventory")
    numbers = plane_reference.numbers
    data = data.replace("true", "1").replace("false", "0")
    targets = {}
    tolerance, = numbers(tests["testExtraOutputsSingly"], "relTol")
    for name in FIELDS:
        variable = "multiPc" if name == "Pc" else "out" + name.replace("CondNum", "ConditionNum")
        targets[name] = numbers(data, variable)
        if len(targets[name]) != 2:
            raise ValueError(f"unexpected target count for {variable}")
        for test, body in tests.items():
            actual = "Pc" if name == "Pc" else "out." + name
            expected = variable + ("(i)" if test.endswith("Singly") else "")
            tail = "" if name in EXACT else ",'RelTol',relTol"
            assertion = f"testCase.verifyEqual({actual},{expected}{tail});"
            if assertion not in re.sub(r"\s+", "", body) or numbers(body, "relTol") != [tolerance]:
                raise ValueError(f"unexpected assertion for {name} in {test}")
    radius, = numbers(data, "multiHBR")
    cases = []
    for i in range(2):
        pair = []
        for k in ("1", "2"):
            r, v, matrix = (numbers(data, "multi" + field + k) for field in ("R", "V", "Cov"))
            if len(r) != 3 or len(v) != 3 or len(matrix) != (9 if k == "1" else 18):
                raise ValueError("unexpected Cartesian state or covariance dimensions")
            m = matrix if k == "1" else matrix[9*i:9*i+9]
            if [m[1], m[2], m[5]] != [m[3], m[6], m[7]]:
                raise ValueError("asymmetric covariance")
            pair.append((r, v, m))
        cases.append((pair, {key: values[i] for key, values in targets.items()}))
    return cases, radius, tolerance


## @brief Recover the three distinct signed eigenvalues by bisecting a cubic.
# @param matrix Row-major symmetric Cartesian position covariance.
# @return Eigenvalues ordered from smallest to largest, before any modification.
def spectrum(matrix):
    a, b, c, _, d, e, _, _, f = matrix
    trace = a + d + f
    minor = a*d + a*f + d*f - b*b - c*c - e*e
    determinant = a*d*f + 2*b*c*e - a*e*e - d*c*c - f*b*b

    ## @brief Evaluate the monic characteristic polynomial at a candidate root.
    # @param x Candidate eigenvalue.
    # @return Signed polynomial residual.
    def polynomial(x):
        return ((x - trace)*x + minor)*x - determinant

    # The derivative roots separate the eigenvalues. A row sum bounds their magnitude.
    bound = 3*max(map(abs, matrix))
    gap = (trace**2 - 3*minor).sqrt()
    ends = [-bound, (trace-gap)/3, (trace+gap)/3, bound]
    roots = []
    for lo, hi in zip(ends, ends[1:]):
        sign = polynomial(lo) < 0
        if (polynomial(hi) < 0) == sign:
            raise ValueError("unresolved covariance spectrum")
        for _ in range(200):
            mid = (lo+hi)/2
            if (polynomial(mid) < 0) == sign:
                lo = mid
            else:
                hi = mid
        roots.append((lo+hi)/2)
    return roots


## @brief Integrate a displaced Gaussian using polynomial moments on the unit disk.
# @param radius Hard-body radius.
# @param means Unsigned miss components in the two principal directions.
# @param variances Positive principal variances.
# @return Disk mass within the convergence domain checked below.
def disk(radius, means, variances):
    terms = []
    exponent = D(0)
    for mean, variance in zip(means, variances):
        exponent -= mean**2/(2*variance)
        linear, quadratic = mean*radius/variance, -radius**2/(2*variance)
        # Expanding exp(linear*x + quadratic*x^2) gives a two-term recurrence.
        # On |x| <= 1 the tail above degree 80 is at most its absolute
        # coefficient majorant evaluated at 8 and divided by 8^81.
        if (8*abs(linear) + 64*abs(quadratic)).exp()/8**81 > D("1e-45"):
            raise ValueError("disk series outside the validated convergence domain")
        series = [D(1), linear]
        for n in range(2, 81):
            series.append((linear*series[-1] + 2*quadratic*series[-2])/n)
        terms.append(series[::2])
    # Odd powers vanish by symmetry. The normalized moments of x^(2i)y^(2j)
    # satisfy M(i,j+1)/M(i,j)=(2j+1)/(2i+2j+4), with M(0,0)=1.
    total, first = D(0), D(1)
    for i, x in enumerate(terms[0]):
        moment = first
        for j, y in enumerate(terms[1]):
            total += x*y*moment
            moment *= D(2*j+1)/(2*i+2*j+4)
        first *= D(2*i+1)/(2*i+4)
    return total*radius**2*exponent.exp()/(2*(variances[0]*variances[1]).sqrt())


## @brief Solve the fixture independently using the exact binary64 driver inputs.
# @param pair Two Cartesian states and inertial position covariances.
# @param radius Combined hard-body radius in meters.
# @return Diagnostics at rectilinear closest approach or None on invalid input, and raw spectra.
def independent(pair, radius):
    (r1, v1, a), (r2, v2, b) = [[list(map(D, part)) for part in body] for body in pair]
    radius = D(radius)
    c = [x+y for x, y in zip(a, b)]
    spectra = [spectrum(m) for m in (a, b, c)]
    eigenvalues = {k: list(map(float, values)) for k, values in
                   zip(("primary", "secondary", "combined"), spectra)}
    if min(spectra[0][0], spectra[1][0]) <= 0:
        return None, eigenvalues
    r = [x-y for x, y in zip(r1, r2)]
    v = [x-y for x, y in zip(v1, v2)]
    cross, unit = plane_reference.cross, plane_reference.unit
    z = unit(cross(r, v))
    x = unit(cross(v, z))
    radial, normal = unit(r1), unit(cross(r1, v1))

    ## @brief Project the combined covariance on a pair of unit directions.
    # @param u First direction.
    # @param w Second direction.
    # @return Covariance along those directions.
    def entry(u, w):
        return sum(u[i]*c[3*i+j]*w[j] for i in range(3) for j in range(3))

    xx, xy, yy = entry(x, x), entry(x, z), entry(z, z)
    gap = ((xx-yy)**2 + 4*xy**2).sqrt()
    major, minor = (xx+yy+gap)/2, (xx+yy-gap)/2
    spectra.append([minor, major])
    eigenvalues["projected"] = [float(minor), float(major)]
    floor = (D("1e-4")*radius)**2
    variances = [max(q, floor) for q in (major, minor)]
    cos2 = (1 + (xx-yy)/gap)/2
    sin2 = 1-cos2
    sigma = 1/(cos2/variances[0] + sin2/variances[1]).sqrt()
    angle = math.degrees(math.atan2(2*xy, xx-yy))/2
    phase = math.degrees(math.acos(sum(i*j for i, j in zip(unit(v1), unit(v2)))))
    rtn = [entry(u, u).sqrt() for u in (radial, cross(normal, radial), normal)]
    conditions = [max(map(abs, roots))/min(map(abs, roots)) for roots in spectra]
    miss = sum(i*j for i, j in zip(r, x))
    pc = disk(radius, [miss*cos2.sqrt(), miss*sin2.sqrt()], variances)
    values = (pc, minor > 0, minor < floor, variances[0].sqrt(), variances[1].sqrt(), angle,
              radius, miss, sigma, *rtn, *conditions, phase)
    return dict(zip(FIELDS, map(float, values))), eigenvalues


## @brief Request one calculation per distinct case and validate all response fields.
# @param driver Compiled conjkit_geometry_reference.
# @param cases Ordered inputs from the pinned source.
# @param radius Hard-body radius in meters.
# @return Ordered dictionaries of native fields or specific error names.
def evaluate(driver, cases, radius):
    batch = []
    for index, (pair, _) in enumerate(cases, 1):
        data = [index, radius]
        for r, v, m in pair:
            data.extend([*r, *v, *(m[i] for i in (0, 3, 4, 6, 7, 8))])
        batch.append(" ".join(map(repr, data)))
    process = subprocess.run([str(driver.resolve())], input="\n".join(batch)+"\n",
                             text=True, capture_output=True, timeout=120, check=True)
    lines = process.stdout.splitlines()
    if len(lines) != len(cases):
        raise ValueError("incomplete native response")
    results = []
    for index, line in enumerate(lines, 1):
        fields = line.split()
        if fields[:1] != [str(index)]:
            raise ValueError("unexpected geometry response order")
        if fields[1:] in (["error"], ["bad_covariance"]):
            results.append(fields[1])
            continue
        if len(fields) != 1+len(FIELDS):
            raise ValueError("incomplete geometry response")
        values = dict(zip(FIELDS, map(float, fields[1:])))
        if (not all(map(math.isfinite, values.values())) or not 0 <= values["Pc"] <= 1
                or values["IsPosDef"] not in (0, 1) or values["IsRemediated"] not in (0, 1)):
            raise ValueError("invalid geometry response")
        results.append(values)
    return results


## @brief Apply exact checks or a pure relative tolerance, including exact zero.
# @param actual Native results or an error name.
# @param expected Reference quantities to check.
# @param tolerance Relative tolerance for floating-point comparisons.
# @return Per-field comparisons with signed relative errors for nonzero targets.
def assess(actual, expected, tolerance):
    checks = {}
    for key, target in expected.items():
        check = dict(target=target, passed=False)
        if isinstance(actual, dict):
            difference = D(actual[key]) - D(target)
            limit = D(0) if key in EXACT else D(tolerance)*abs(D(target))
            check["passed"] = abs(difference) <= limit
            if target:
                check["relative_error"] = float(difference/D(target))
        checks[key] = check
    return checks


## @brief Evaluate every published assertion and separately test the native input contract.
# @param root Git repository with pinned CARA data.
# @param driver Compiled geometry diagnostic program.
# @return Independent and published comparison counts with per-case evidence.
def audit(root, driver):
    cases, radius, tolerance = fixtures(root)
    results = evaluate(driver, cases, radius)
    rows = []
    with localcontext() as context:
        context.prec = 80
        for index, ((pair, published), actual) in enumerate(zip(cases, results), 1):
            expected, spectra = independent(pair, radius)
            row = dict(case=index, native=actual, eigenvalues_m2=spectra,
                       published=assess(actual, published, tolerance))
            if expected is None:
                row["required_error"] = "bad_covariance"
                row["independent_passed"] = actual == row["required_error"]
            else:
                row["independent"] = assess(actual, expected, INDEPENDENT_TOLERANCE)
                row["independent_passed"] = all(v["passed"] for v in row["independent"].values())
            row["published_passed"] = all(v["passed"] for v in row["published"].values())
            rows.append(row)
    summary = {}
    for key in ("published", "independent"):
        checks = [q for row in rows for q in row.get(key, {}).values()]
        summary[key] = dict(fields=len(checks), fields_passed=sum(q["passed"] for q in checks),
                            cases=len(rows), cases_passed=sum(row[key+"_passed"] for row in rows))
    invalid = [row for row in rows if "required_error" in row]
    summary["independent"].update(
        required_rejections=len(invalid),
        correct_rejections=sum(row["independent_passed"] for row in invalid))
    return dict(commit=compare.CARA_COMMIT, published_relative_tolerance=tolerance,
                independent_relative_tolerance=INDEPENDENT_TOLERANCE, exact=EXACT,
                scope="Each shared scalar and vectorized case counted once. "
                      "Invalid inputs earn no published matches.",
                independent="80-digit decimal projection at rectilinear closest approach, "
                            "cubic eigenvalue bisection and disk moments. Angles use binary64.",
                summary=summary, rows=rows)


## @brief Report the two comparisons separately without importing external fixtures.
# @return Zero when selected checks pass, one for disagreement or two for unusable input.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="local repository at the pinned CARA commit")
    parser.add_argument("driver", type=Path, help="built conjkit_geometry_reference executable")
    parser.add_argument("--check", choices=("independent", "published", "both"), default="both")
    args = parser.parse_args()
    try:
        report = audit(args.root, args.driver)
        print(json.dumps(report, allow_nan=False, indent=2))
    except (compare.ReferenceUnavailable, OSError, ArithmeticError, ValueError,
            subprocess.SubprocessError) as exc:
        print(exc, file=sys.stderr)
        return 2
    return int(any(q["cases"] != q["cases_passed"] for key, q in report["summary"].items()
                   if args.check in ("both", key)))


if __name__ == "__main__":
    raise SystemExit(main())
