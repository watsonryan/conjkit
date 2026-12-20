#!/usr/bin/env python3
## @file credibility_reference.py
# @brief Compare native and pinned CARA credibility kernels with constructed exact optima.
# @author Watson
"""Execute verified local CARA sources in Octave and test the native credibility driver."""

import argparse
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

if __package__:
    from . import capture, compare
else:
    import capture
    import compare


## @brief Construct 64 principal planes, including the disk interior and boundary.
# @return Pairs of SI input rows and analytic scores.
def planes():
    yield (1., 0., 0., 2., .5), 1.
    yield (1., -.3, .4, .25, 1.), 1.
    yield (1., 0., 1., .5, 2.), 1.
    yield (1., 3., 4., 2., 2.), math.exp(-2.)
    for i in range(60):
        radius = (1., 10., 25.)[i % 3]
        sx, sy = ((.25, 2.), (1., 1.), (2., .5), (.75, .125))[i % 4]
        theta = (i + .5) * 2 * math.pi / 60
        a, b = math.cos(theta), math.sin(theta)
        k = .25 + (i % 5) * .5
        # With n=(a,b) and D=diag(sx^2,sy^2), m/R=(I+kD)n makes Rn
        # the constrained optimum and k^2 n' D n the squared distance.
        x, y = radius*a*(1+k*sx*sx), radius*b*(1+k*sy*sy)
        md2 = k*k*((a*sx)**2 + (b*sy)**2)
        yield (radius, x, y, radius*sx, radius*sy), math.exp(-md2/2)


## @brief Small vector product used only in the analytic fixture generator.
# @param a First three-vector.
# @param b Second three-vector.
# @return Dot product.
def dot(a, b):
    return math.fsum(x*y for x, y in zip(a, b))


## @brief Generate a sampled sequence with known inward and outward optima on the unit sphere.
# @return Pairs of time, Gaussian mean and covariance rows in SI and their exact scores.
def history():
    A = ((1.2, .12, -.03), (.12, .95, .06), (-.03, .06, .79))
    S = ((.8, .05, .03), (.05, .9, -.06), (.03, -.06, .72))
    skew = ((.1, -.03, .05), (.06, .11, -.07), (-.09, .03, .09))
    for i in range(64):
        z = (2*i+1)/64 - 1
        theta = i*math.pi*(3-math.sqrt(5))
        rho = math.sqrt(1-z*z)
        n = (rho*math.cos(theta), rho*math.sin(theta), z)
        k, tau = .5 + ((5*i+1) % 13)/8, (0., .5, .75)[i % 3]
        K = skew if i % 4 else ((0., 0., 0.),)*3
        B = [[dot(row, col) for col in A] for row in K]
        C = [[S[j][l] + dot(B[max(j, l)], K[min(j, l)]) for l in range(3)] for j in range(3)]

        # Pick w=k*n+tau*K'*n, r=n+A*w. At n, conditional velocity is
        # tau*S*n on the outward branch or -n on the inward branch.
        # Replacing the velocity penalty by 2*tau*mu - tau^2*variance
        # is a lower bound with equality at n. For another unit direction
        # n+d this quadratic increases by d' (inv(A)+kI+tau*(K+K')-tau^2*S) d.
        # Its least eigenvalue exceeds 1/1.4+.5-2*.75*.3-.75^2*1.1 > 0
        # by row sums for A, S and the Frobenius norm of K.
        w = [k*x + tau*dot(col, n) for x, col in zip(n, zip(*K))]
        shift = [dot(row, w) for row in A]
        r = [x+y for x, y in zip(n, shift)]
        sn = [dot(row, n) for row in S]
        v = [dot(row, shift) + (tau*s if tau else -x) for row, s, x in zip(K, sn, n)]
        md2 = dot(w, shift) + tau*tau*dot(n, sn)
        blocks = [x for matrix in (A, B, C) for row in matrix for x in row]
        yield (i-32, *r, *v, *blocks), math.exp(-md2/2)


## @brief Write round-trip SI inputs for both engines without exposing target values.
# @param path Destination in a temporary workspace.
# @param cases Iterable of input rows and analytic scores.
# @return Ordered scores for checking both engines.
def write(path, cases):
    targets = []
    with path.open("w") as stream:
        for row, target in cases:
            print(*row, file=stream)
            targets.append(target)
    return targets


## @brief Execute the exact pinned functions with no network or checkout writes.
# @param root Local Git checkout of the pinned revision.
# @param stage Private directory containing synthetic input tables.
def octave(root, stage):
    capture.stage_sources(root, stage)
    directory = stage / "sdk/DistributedMatlab/CredibilityOfCollision"
    source = (directory / "Uc3D_Credibility.m").read_bytes()
    # Also expose the unmodified local angular objective for a separate tight solve.
    start = source.index(b"function MD2eff = MD2effectiveFromAzAx(")
    (stage / "MD2effectiveFromAzAx.m").write_bytes(source[start:])
    probe = Path(__file__).with_name("credibility_probe.m")
    (stage / probe.name).write_bytes(probe.read_bytes())
    result = subprocess.run(["octave-cli", "-qf", "--no-history", "--eval", "credibility_probe"],
                            cwd=stage, env=dict(os.environ, OCTAVE_PATH="", MATLABPATH=""),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
    if result.returncode:
        raise ValueError(result.stdout[-2048:].decode(errors="replace"))


## @brief Require a complete, finite sequence of positive scores.
# @param text Whitespace-delimited driver response.
# @param count Expected number of values.
# @return Binary64 scores.
def scores(text, count):
    values = list(map(float, text.split()))
    if len(values) != count or not all(0 < x <= 1 for x in values):
        raise ValueError("missing or invalid credibility scores")
    return values


## @brief Print the maximum relative difference and enforce per-case agreement.
# @param name Name of the independent comparison.
# @param actual Computed values.
# @param expected Reference values, all positive.
# @param tolerance Maximum accepted relative error.
# @return True only when all cases pass.
def check(name, actual, expected, tolerance):
    if not expected or len(actual) != len(expected):
        raise ValueError("incomplete comparison")
    errors = [abs(x/y-1) for x, y in zip(actual, expected)]
    passed = sum(e <= tolerance for e in errors)
    print(f"{name} {passed}/{len(expected)} max_relative={max(errors):.8g} limit={tolerance:g}")
    return passed == len(expected)


## @brief Run the synthetic comparisons and check the sampled peak.
# @param root Trusted local external repository.
# @param driver Native validation executable.
# @param stage Temporary input, source and result directory.
# @return True if every comparison passes.
def run(root, driver, stage):
    plane, series = stage / "planes.dat", stage / "history.dat"
    disk = write(plane, planes())
    sphere = write(series, history())
    n, m = len(disk), len(sphere)
    if (n, m) != (64, 64):
        raise ValueError("incomplete synthetic coverage")
    native = scores(subprocess.check_output([driver, plane, series], text=True, timeout=120), n+m+1)
    octave(root, stage)
    source = scores((stage / "source.dat").read_text(), n+m+1)
    refined = scores((stage / "refined.dat").read_text(), m)
    for values in (native, source):
        if values[-1] != max(values[n:-1]):
            raise ValueError("invalid sampled maximum")
    print("CARA commit", compare.CARA_COMMIT)
    # The pinned default searches from a Lebedev grid with TolFun=1e-5
    # and angular TolX~0.00465. Check its raw results separately from a
    # tighter evaluation of the same objective and the two analytic tests.
    return all([
        check("2D native vs analytic", native[:n], disk, 1e-12),
        check("2D native vs source", native[:n], source[:n], 1e-12),
        check("3D native vs analytic", native[n:-1], sphere, 1e-10),
        check("3D native vs source default", native[n:-1], source[n:-1], 1e-4),
        check("3D native vs source objective refined", native[n:-1], refined, 1e-10),
        check("3D native sampled peak vs analytic", native[-1:], [max(sphere)], 1e-10),
        check("3D native sampled peak vs source default", native[-1:], source[-1:], 1e-4),
    ])


## @brief Parse the external Git root and local validation executable.
# @return Zero for complete agreement, one for a mismatch and two for an unavailable comparison.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("driver", type=Path)
    args = parser.parse_args()
    try:
        with TemporaryDirectory() as directory:
            return int(not run(args.root, args.driver, Path(directory)))
    except (compare.ReferenceUnavailable, OSError, ValueError, subprocess.SubprocessError) as exc:
        print(exc, file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
