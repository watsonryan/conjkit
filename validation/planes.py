## @file planes.py
# @brief Check eight projected kernels against independent high-precision Cartesian moments.
# @author Watson
"""Read only verified CDMs. Report each error against the corresponding shape and orientation."""

import argparse
from decimal import Decimal as D, localcontext
import json
from pathlib import Path
import subprocess

if __package__:
    from . import compare, generate, moments, precision, projection
else:
    import compare
    import generate
    import moments
    import precision
    import projection

## @brief Probability columns in the validation driver.
NAMES = ("disk", "elrod", "principal_circle", "foster_circle", "principal_square", "principal_equal_area",
         "foster_square", "foster_equal_area")
## @brief Pi to more significant digits than the larger working precision.
PI = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286208998"
       "628034825342117067982148086513282306647093844609550582231725359408")


## @brief Expand the Cartesian density in the actual square axes.
# @param g Mean, covariance and radius in Decimal SI units.
# @param principal Select principal axes or align to the nominal miss.
# @param area Select the equal-area square or the circumscribed region.
# @param degree Total polynomial degree or None for an automatic budget.
# @return Estimated mass and total degree.
def _square(g, principal, area, degree=None):
    x, y, a, b, d, w = g
    if area:
        w = w * PI.sqrt() / 2
    if principal:
        gap = ((a-d)**2 + 4*b*b).sqrt()
        if not gap and (x or y):
            raise ValueError("undefined principal basis")
        u, v = (2*b, d-a+gap) if d > a else (a-d+gap, 2*b)
        if not gap:
            u = D(1)
    else:
        u, v = x, y
    length = (u*u + v*v).sqrt()
    if not length or w <= 0:
        raise ValueError("invalid square")
    u, v = u/length, v/length
    det = a*d - b*b
    if a <= 0 or det <= 0:
        raise ValueError("invalid covariance")
    grad_x, grad_y = (d*x-b*y)/det, (a*y-b*x)/det
    offset = (x*grad_x+y*grad_y)/2
    linear = w*(u*grad_x+v*grad_y), w*(u*grad_y-v*grad_x)
    xx = -w*w*(d*u*u-2*b*u*v+a*v*v)/det
    yy = -w*w*(d*v*v+2*b*u*v+a*u*u)/det
    xy = w*w*((d-a)*u*v+b*(u*u-v*v))/det
    if degree is None:
        degree = moments._degree(sum(map(abs, linear))+abs(xy)-(xx+yy)/2)
    mean = moments._average(*linear, xx, xy, yy, degree, box=True)
    return 2*w*w*(-offset).exp()*mean/(PI*det.sqrt()), degree


## @brief Check two degrees and precisions for a particular Gaussian square.
# @param g Projected mean, covariance and radius.
# @param principal Select eigenvectors instead of the miss direction.
# @param area Use a square with area equal to the disk.
# @return Gaussian probability as a 55-digit Decimal.
def square(g, principal, area=False):
    with localcontext() as ctx:
        ctx.prec = 90
        a, degree = _square(g, principal, area)
        ctx.prec = 125
        b, _ = _square(g, principal, area, degree + 32)
        if not 0 < b < 1 or abs(a/b-1) > D("1e-60"):
            raise ValueError("unresolved square series")
        ctx.prec = 55
        return +b


## @brief Require an ordered estimate for every method and every submitted row.
# @param text Driver output.
# @param rows Requested identifiers in ascending order.
# @return Estimates in their original binary64 representation converted to Decimal.
def parse(text, rows):
    lines = text.splitlines()
    if len(lines) != len(rows):
        raise ValueError("incomplete batch")
    results = {}
    for n, line in zip(rows, lines):
        values = line.split()
        if len(values) != 1+len(NAMES) or values[0] != str(n) or n in results:
            raise ValueError("missing or misordered result")
        estimates = [D.from_float(float(v)) for v in values[1:]]
        if not all(v.is_finite() and 0 < v < 1 for v in estimates):
            raise ValueError("invalid probability")
        results[n] = estimates
    return results


## @brief Project each case independently and record all eight relative errors.
# @param driver Compiled conjkit_planes executable.
# @param cases Mapping of ID and input vectors keyed by row.
# @return Per-method summaries and row evidence.
def audit(driver, cases):
    batch = "".join(f"{n} " + " ".join(map(repr, v)) + "\n"
                    for n, (_, v) in sorted(cases.items()))
    result = subprocess.run([str(driver.resolve())], text=True, capture_output=True,
                            input=batch, timeout=120, check=True)
    actual = parse(result.stdout, sorted(cases))
    rows = []
    for n, values in actual.items():
        key, data = cases[n]
        g = projection.project(data)
        mass = moments.disk(*g)
        refs = [mass]*4 + [square(g, axes, area) for axes in (True, False)
                           for area in (False, True)]
        errors = [precision.relative(x, y) for x, y in zip(values, refs)]
        rows.append(dict(row=n, key=key, actual=list(map(str, values)),
                         reference=list(map(str, refs)), relative=list(map(str, errors))))
    summary = {}
    for i, name in enumerate(NAMES):
        errors = [D(row["relative"][i]) for row in rows]
        summary[name] = dict(passed=sum(e <= D(str(compare.RTOL)) for e in errors),
                             worst=str(max(errors)))
    return dict(methods=NAMES, tolerance=compare.RTOL, total=len(rows), summary=summary, rows=rows)


## @brief Construct the same 128 cases used by the disk regression without external inputs.
# @return Reproducible SI vectors with correlated, anisotropic RTN blocks.
def synthetic():
    import random
    if __package__:
        from .test_generate import sampled_encounter
    else:
        from test_generate import sampled_encounter
    rng = random.Random(20261218)
    return {n: (f"synthetic-{n}", sampled_encounter(rng)) for n in range(128)}


## @brief Run the verified corpus and fail if any method misses the common accuracy target.
# @return Zero for complete agreement and one for numerical disagreement.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--handoff", type=Path)
    parser.add_argument("--fixtures", type=Path)
    parser.add_argument("--synthetic", action="store_true")
    args = parser.parse_args()
    if args.synthetic:
        if args.handoff or args.fixtures:
            parser.error("choose exactly one input corpus")
        cases = synthetic()
    elif args.handoff and args.fixtures:
        cases = generate.requests(args.handoff, args.fixtures)
    else:
        parser.error("supply --synthetic or both --handoff and --fixtures")
    report = audit(args.driver, cases)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(json.dumps(report["summary"], indent=2))
    return int(any(v["passed"] != report["total"] for v in report["summary"].values()))


if __name__ == "__main__":
    raise SystemExit(main())
