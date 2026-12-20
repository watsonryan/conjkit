#!/usr/bin/env python3
## @file uncertainty_reference.py
# @brief Compare independent native uncertainty studies with pinned CARA fixture assertions.
# @author Watson
"""Run the published dilution, Frisbee example and explicit-density checks without MATLAB."""
import argparse
import math
import re
from pathlib import Path
import subprocess
import sys

if __package__:
    from . import compare, generate, plane_inputs
else:
    import compare
    import generate
    import plane_inputs


## @brief Cross product of two Cartesian vectors.
# @param a Left factor.
# @param b Right factor.
# @return The right-handed vector product.
def cross(a, b):
    return [a[i-2]*b[i-1] - a[i-1]*b[i-2] for i in range(3)]


## @brief Normalize one nonzero fixture direction.
# @param a Input vector.
# @return Unit vector.
def unit(a):
    length = math.hypot(*a)
    return [x/length for x in a]


## @brief Decode a verified fixture at a single instant, in meters and seconds.
# @param fields One object block.
# @param density Whether the fixture contains full RTN density responses in rotating axes.
# @param factor Covariance multiplier for a separate-scaling regression.
# @return Flat vector of inputs to the native test driver.
def vector(fields, density, factor):
    r = [generate.quantity(fields, k, "km", 1000) for k in "XYZ"]
    v = [generate.quantity(fields, k + "_DOT", "km/s", 1000) for k in "XYZ"]
    names = ["R", "T", "N"]
    if density:
        names += ["RDOT", "TDOT", "NDOT"]
    n = len(names)
    c = [[0.]*n for _ in names]
    for i, row in enumerate(names):
        for j in range(i+1):
            units = "m**2" if i < 3 else "m**2/s" if j < 3 else "m**2/s**2"
            c[i][j] = c[j][i] = factor*generate.quantity(fields, f"C{row}_{names[j]}", units)
    if not density:
        if fields["REF_FRAME"] != "EME2000":
            raise ValueError("unexpected sample frame")
        return r + v + sum(c, [])
    if fields["REF_FRAME"] != "ITRF":
        raise ValueError("unexpected DCP fixture frame")
    # These scalar comparisons are invariant under one shared rotation.
    # Use instantaneously aligned inertial axes with the nominal Earth rate.
    # Ignore polar motion and length-of-day changes only for the 0.5% fixture check.
    spin = cross([0., 0., 7.29211514688124e-5], r)
    v = [x+y for x, y in zip(v, spin)]
    radial = unit(r)
    normal = unit(cross(r, v))
    triad = [radial, cross(normal, radial), normal]
    response = []
    for label in ["Pos", "Vel"]:
        parts = fields["COMMENT DCP Sensitivity Vector RTN " + label].split()
        if len(parts) != 4 or parts[-1] not in ("[m]", "[m/sec]"):
            raise ValueError("unexpected density response")
        raw = list(map(float, parts[:3]))
        response += [math.fsum(raw[j]*triad[j][i] for j in range(3)) for i in range(3)]
    for u, w in [(0, 0), (3, 0), (3, 3)]:
        for i in range(3):
            for j in range(3):
                a, b = (max(i, j), min(i, j)) if u == w else (i, j)
                v.append(math.fsum(triad[k][a]*c[u+k][w+l]*triad[l][b]
                                   for k in range(3) for l in range(3)))
    return r + v + [float(fields["COMMENT DCP Density Forecast Uncertainty"])] + response


## @brief Read only the immutable Git object and extract the two object blocks.
# @param root Pinned local CARA repository.
# @param name Repository-relative fixture path.
# @return Two dictionaries, in message order.
def bodies(root, name):
    raw = plane_inputs.git_bytes(root, "cat-file", "blob", f"{compare.CARA_COMMIT}:{name}")
    blocks = []
    for line in raw.decode("utf-8-sig").splitlines():
        key, sep, value = line.partition("=")
        if not sep:
            continue
        if key.strip() == "OBJECT":
            blocks.append({})
        if blocks:
            blocks[-1][key.strip()] = value.strip()
    if [b["OBJECT"] for b in blocks] != ["OBJECT1", "OBJECT2"]:
        raise ValueError("unexpected objects")
    return blocks


## @brief Generate the selected comparisons with their published assertions.
# @param root Pinned Git database containing the external numerical table.
# @return Path, method, radius, two covariance scales, expected value and expected flag.
def cases(root):
    base = "DataFiles/SampleCDMs/"
    for radius, value in [(5, .000043), (10, .000171)]:
        yield base + "FrisbeeMaxPcTestCase_Test01.cdm", "F", radius, (1, 1), value, None
    # Read numeric assertions directly from the pinned external source.
    unit = "DistributedMatlab/Maximum2DPc/UnitTests/FrisbeeMaxPc_UnitTest.m"
    raw = plane_inputs.git_bytes(root, "cat-file", "blob", f"{compare.CARA_COMMIT}:{unit}")
    checks = re.findall(rb"HBR\s*=\s*(\d+);\s+Accuracy\s*=\s*1E-4;\s+expSolution\s*=\s*([.0-9]+);"
                        rb".*?SampleCDMs/(AlfanoTestCase[0-9]+\.cdm)", raw, re.S)
    if len(checks) != 11:
        raise ValueError("incomplete Frisbee paired fixture table")
    for radius, value, path in checks:
        yield base + path.decode("ascii"), "P", int(radius), (1, 1), float(value), None
    rows = re.findall(rb"expSolution\s*=\s*\[([^]]+)\];.*?SampleCDMs/(SingleCovTestCase[^']+)", raw, re.S)
    if len(rows) != 14:
        raise ValueError("incomplete Frisbee square reference table")
    for numbers, path in rows:
        values = list(map(float, numbers.split()))
        if len(values) != 4:
            raise ValueError("malformed square fixture")
        for j, value in enumerate(values):
            yield base + path.decode("ascii"), "AB"[j % 2], (70, 20)[j // 2], (1, 1), value, None
    for i, (label, radius, value) in enumerate([
            ("HighPc", 20, .999), ("MaxRadialSigma", 100, .999),
            ("MaxIntrackSigma", 100, .091), ("MaxCrossTrackSigma", 100, .00573),
            ("MinMiss", 20, .999)], 1):
        path = f"{base}OmitronTestCase_Test{i:02d}_{label}.cdm"
        yield path, "C", radius, (1, 1), value, 11
        if i == 1:
            yield path, "S", radius, (.001, 1), None, 1
            yield path, "S", radius, (1, 1.e-6), None, 10
            yield path, "C", radius, (.001, 1.e-6), None, 0
    folder = "DistributedMatlab/Utils/CovarianceDeCorrelationCode/UnitTests/InputFiles/"
    for i, value in [(1, 8.16e-6), (3, 3.20e-5)]:
        yield folder + f"DensityDecorrelationTestCaseCDM{i:02d}.txt", "D", 6, (1, 1), value, None


## @brief Compare scalar outputs and categorical decisions without relaxing tolerances.
# @return Zero for a complete pass, one for calculation differences, two for input failures.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("driver", type=Path)
    args = parser.parse_args()
    failed = 0
    try:
        for name, method, radius, scales, target, flag in cases(args.root):
            values = [method, radius]
            for block, scale in zip(bodies(args.root, name), scales):
                values.extend(vector(block, method == "D", scale))
            result = subprocess.run([args.driver, "--reference"], text=True, capture_output=True,
                                    input=" ".join(map(str, values)), timeout=30, check=False)
            if result.stderr:
                print(result.stderr.strip(), file=sys.stderr)
            fields = result.stdout.split()
            valid = result.returncode == 0 and len(fields) == (1 if flag is None else 2)
            if valid:
                q = float(fields[0])
                valid = math.isfinite(q) and 0 <= q <= 1
                if method == "P":
                    valid = valid and q >= target*(1.-1.e-4)
                elif target is not None:
                    tol = 5.e-7 if method == "F" else (.01 if method in "AB" else .005)*target
                    valid = valid and abs(q-target) <= tol
                if flag is not None:
                    valid = valid and int(fields[1]) == flag
            failed += not valid
            print("PASS" if valid else "FAIL", Path(name).stem, method, radius, scales,
                  result.stdout.strip() or f"driver status {result.returncode}")
    except (compare.ReferenceUnavailable, OSError, ValueError, KeyError, subprocess.TimeoutExpired) as exc:
        print(exc, file=sys.stderr)
        return 2
    return int(failed > 0)


if __name__ == "__main__":
    sys.exit(main())
