#!/usr/bin/env python3
## @file ephemeris_reference.py
# @brief Run the native full-day orbital analysis on the pinned NASA OEM pair.
# @author Watson
"""Check resolved native mesh changes and the separate NASA three-significant-digit fixture."""
import argparse
from datetime import datetime
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

if __package__:
    from . import capture, compare, plane_inputs
else:
    import capture
    import compare
    import plane_inputs


## @brief Published assertions from EphemerisPcUnitTest.m, ordered as in the driver response.
TARGETS = dict(Nc=2.58e-4, PcMax=2.58e-4, PcMin=8.82e-5, Ncmn=2.57e-4,
               Ncmx=2.58e-4, Uc=2.38e-7)


## @brief Materialize the exact two immutable test products in a temporary directory.
# @param root Local external Git object database.
# @param folder Temporary directory for the child program.
# @return Primary and secondary OEM paths.
def inputs(root, folder):
    files = []
    prefix = "DistributedMatlab/EphemerisPc/Example/HighRelVelLEO/Inputs/"
    for label in ("Primary", "Secondary"):
        name = label + "_202208220000_to_202208222359_26740pts.oem"
        path = Path(folder, name)
        data = plane_inputs.git_bytes(root, "cat-file", "blob",
                                      f"{compare.CARA_COMMIT}:{prefix}{name}")
        path.write_bytes(data)
        files.append(path)
    return files


## @brief Run a preconfigured time mesh and verify the complete driver response.
# @param driver Built test_ephemeris_pc executable.
# @param mode Baseline or refined numerical controls.
# @param paths Exact primary and secondary products.
# @return Named numerical estimates.
def run(driver, mode, paths):
    data = subprocess.check_output([driver, mode, *paths], text=True, timeout=1200)
    values = list(map(float, data.split()))
    if len(values) != len(TARGETS) or not all(math.isfinite(q) and q > 0 for q in values):
        raise ValueError("invalid orbital diagnostics")
    nc, upper, lower, low, high, _ = values
    if not (lower <= upper <= nc and low <= nc <= high):
        raise ValueError("inconsistent probabilities or interpolation range")
    return dict(zip(TARGETS, values))


## @brief Normalize just the two pinned, synchronized products for external source execution.
# @param path OEM input with a Cartesian covariance at each state.
# @param destination Whitespace-delimited elapsed seconds, km states and km covariance entries.
def external_inputs(path, destination):
    lines = path.read_text().splitlines()
    states, matrices = [], []
    for i, line in enumerate(lines):
        if line.startswith("2022-"):
            stamp, *state = line.split()
            if len(state) != 6:
                raise ValueError("invalid state record")
            t = (datetime.fromisoformat(stamp)-datetime(2022, 8, 22)).total_seconds()
            states.append((stamp, [str(t), *state]))
        if line.startswith("EPOCH = "):
            if lines[i+1].strip() != "COV_REF_FRAME = EME2000":
                raise ValueError("invalid covariance frame")
            rows = [lines[i+2+j].split() for j in range(6)]
            matrix = [rows[max(j, k)][min(j, k)] for j in range(6) for k in range(6)]
            matrices.append((line.split()[-1], matrix))
    if len(states) != len(matrices) or len(states) != 2969:
        raise ValueError("incomplete OEM fixture")
    with destination.open("w") as handle:
        for (first, x), (second, p) in zip(states, matrices):
            if first != second:
                raise ValueError("asynchronous fixture epochs")
            print(*x, *p, file=handle)


## @brief Expose the pinned rate function and run a separate Octave comparison driver.
# @param stage Temporary workspace populated by capture.stage_sources.
# @param name Driver function shipped with the validation suite.
def probe(stage, name):
    src = stage / "sdk/DistributedMatlab/EphemerisPc/src/EphPc.m"
    data = src.read_bytes()
    start = data.index(b"function [Ncdot,Ucdot,Vcdot,Scdot,MDeff,out] = calc_Ncdot(")
    # Octave does not expose file-local functions by name outside their file.
    # Give the exact local function and helpers a temporary entry point.
    (stage / "calc_Ncdot.m").write_bytes(data[start:])
    # Scalar Student t CDF for the Welch test in environments without Octave statistics.
    (stage / "tcdf.m").write_text(
        "% @file tcdf.m\n% @brief Scalar Student t CDF.\n% @author Watson\n"
        "function p=tcdf(t,nu)\n"
        "p=.5*betainc(nu/(nu+t*t),nu/2,.5);\n"
        "if t>0, p=1-p; end\nend\n")
    driver = Path(__file__).with_name(name + ".m")
    (stage / driver.name).write_bytes(driver.read_bytes())
    result = subprocess.run(["octave-cli", "-qf", "--no-history", "--eval", name],
                            cwd=stage, env=dict(os.environ, OCTAVE_PATH="", MATLABPATH="",
                                                OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
                                                OMP_NUM_THREADS="1"),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=1800)
    if result.returncode:
        raise ValueError(result.stdout[-2048:].decode(errors="replace"))


## @brief Run unmodified EphPc and re-integrate the same source rate on an independent grid.
# @param root Local Git database for the fixed CARA revision.
# @param paths Two immutable OEM products in a fresh temporary directory.
# @return Default source results and independent uniform-time quadrature of source rates.
def octave(root, paths):
    stage = paths[0].parent
    capture.stage_sources(root, stage)
    for i, path in enumerate(paths, 1):
        external_inputs(path, stage / f"object{i}.dat")
    probe(stage, "ephemeris_probe")
    output = (stage / "comparison.txt").read_text().splitlines()
    if len(output) != 2 or any(len(line.split()) != len(TARGETS) for line in output):
        raise ValueError("incomplete Octave response")
    return [dict(zip(TARGETS, map(float, line.split()))) for line in output]


## @brief Evaluate the specified check, reporting both comparisons without changing tolerances.
# @return Zero for success, one for a mismatch, two for an input or driver error.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--crossing", action="store_true",
                        help="isolate time and surface quadrature on a seven-epoch crossing")
    parser.add_argument("--check", choices=["published", "refinement", "both"], default="both")
    parser.add_argument("--octave", action="store_true",
                        help="run the pinned external source and independently integrate its rate")
    args = parser.parse_args()
    try:
        with TemporaryDirectory() as folder:
            if args.crossing:
                stage = Path(folder)
                capture.stage_sources(args.root, stage)
                probe(stage, "crossing_probe")
                rows = (stage / "crossing.txt").read_text().splitlines()
                native = subprocess.check_output([args.driver, "--crossing"], text=True, timeout=90)
                if len(rows) != 2 or len(native.splitlines()) != 2:
                    raise ValueError("incomplete crossing diagnostics")
                print("velocity_variance_m2_s2 default uniform polar16 polar32 sampled orbital")
                for line, cpp in zip(rows, native.splitlines()):
                    variance, default, uniform, polar16, polar32 = map(float, line.split())
                    sampled, orbital = map(float, cpp.split())
                    print(line, cpp)
                    if not all(math.isfinite(x) and x > 0 for x in
                               (default, uniform, polar16, polar32, sampled, orbital)):
                        return 1
                    if not math.isclose(polar16, polar32, rel_tol=1.e-11):
                        return 1
                    if not math.isclose(orbital, polar32, rel_tol=1.e-6):
                        return 1
                    if variance == 0 and not math.isclose(sampled, .001699767294460627, rel_tol=1.e-12):
                        return 1
                return 0
            paths = inputs(args.root, folder)
            first = run(args.driver, "--reference", paths)
            second = run(args.driver, "--refined", paths)
            if args.octave:
                default, uniform = octave(args.root, paths)
    except (compare.ReferenceUnavailable, OSError, ValueError, subprocess.SubprocessError) as exc:
        print(exc, file=sys.stderr)
        return 2
    print("quantity baseline refined relative_change source_target source_match")
    stable = matched = True
    for name, expected in TARGETS.items():
        error = abs(first[name]/second[name] - 1.)
        # Envelope extrema and interpolation scatter use the final discrete grid.
        tolerance = 1.e-8 if name in ("Nc", "PcMax", "PcMin") else 1.e-5
        stable &= error <= tolerance
        match = float(format(second[name], ".3g")) == expected
        matched &= match
        print(name, first[name], second[name], error, expected, match)
    print("native refinement", "PASS" if stable else "FAIL")
    print("published assertions", "PASS" if matched else "FAIL")
    oracle_ok = True
    if args.octave:
        print("quantity source_default source_uniform native_vs_uniform_relative")
        for name in TARGETS:
            if not (0 < default[name] < 1 and 0 < uniform[name] < 1):
                return 2
            change = abs(second[name]/uniform[name]-1.)
            oracle_ok &= float(format(default[name], ".3g")) == TARGETS[name] and change <= 1.e-3
            print(name, default[name], uniform[name], change)
        print("source replay and uniform rate comparison", "PASS" if oracle_ok else "FAIL")
    return int(not oracle_ok or (args.check != "published" and not stable) or
               (args.check != "refinement" and not matched))


if __name__ == "__main__":
    sys.exit(main())
