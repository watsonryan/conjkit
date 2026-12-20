#!/usr/bin/env python3
## @file plane_inputs.py
# @brief Write verified binary64 cases for plane capture without decimal re-parsing.
# @author Watson
"""Prepare binary inputs for capture_plane.m under MATLAB or Octave."""
import argparse
import csv
from decimal import InvalidOperation
import os
from pathlib import Path
import struct
import subprocess
import sys

if __package__:
    from . import compare, generate
else:
    import compare
    import generate


## @brief Query the supplied local object database without replacement objects or fetches.
# @param root Git checkout whose objects supply the trusted source bytes.
# @param args Git subcommand and arguments for reading the revision or one blob.
# @param payload Optional batch of object names on standard input.
# @return Unmodified command output, including any source line endings.
def git_bytes(root, *args, payload=None):
    env = os.environ.copy()
    for key in ("GIT_DIR", "GIT_WORK_TREE", "GIT_COMMON_DIR", "GIT_OBJECT_DIRECTORY",
                "GIT_ALTERNATE_OBJECT_DIRECTORIES"):
        env.pop(key, None)
    env.update(GIT_ALLOW_PROTOCOL="", GIT_NO_LAZY_FETCH="1")
    try:
        return subprocess.check_output(["git", "--no-replace-objects", "-C", root, *args],
                                       env=env, stderr=subprocess.PIPE, input=payload)
    except (OSError, subprocess.CalledProcessError) as exc:
        raise compare.ReferenceUnavailable(f"cannot read local Git object {args[-1]}: {exc}") from exc


## @brief Verify the pinned revision and exact plane functions before capture.
# @param root Absolute or relative path to the external Git tree.
# @return None. Reject files that differ from their pinned Git blobs.
def verify_functions(root):
    revision = git_bytes(root, "rev-parse", "--verify", "HEAD")
    if revision.strip() != compare.CARA_COMMIT.encode("ascii"):
        raise ValueError("CARA checkout does not match the pinned commit")
    files = {
        "ProbabilityOfCollision": ("PcCircle",),
        "ProbabilityOfCollision/Utils": ("CheckAndResizeCov", "CheckAndResizePosVel",
                                          "FindNearbyCA", "Product3x3", "eig2x2"),
        "Utils/AugmentedMath": ("GenGCQuad", "cov_make_symmetric", "erf_vec_dif"),
        "Utils/CovarianceTransformations": ("RIC2ECI",),
    }
    for directory, names in files.items():
        for name in names:
            relative = f"DistributedMatlab/{directory}/{name}.m"
            data = compare.reference_bytes(root / relative)
            pinned = git_bytes(root, "cat-file", "blob", f"{compare.CARA_COMMIT}:{relative}")
            if data != pinned:
                raise ValueError(f"modified reference function: {name}")


## @brief Check the external revision and all fixtures before writing data.
# @param argv Optional command line containing the handoff, checkout and destination paths.
# @return Zero for success, two for invalid data or output failure, three for unavailable inputs.
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("handoff", type=Path)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args(argv)
    try:
        verify_functions(args.root)
        cases = generate.requests(args.handoff, args.root / "DataFiles/PcTestCaseCDMs")
        payload = b"".join(struct.pack("<26d", row, *cases[row][1]) for row in range(2, 55))
        with args.output.open("xb") as stream:
            stream.write(payload)
    except compare.ReferenceUnavailable as exc:
        print(exc, file=sys.stderr)
        return compare.EXIT["reference_unavailable"]
    except (OSError, ValueError, KeyError, csv.Error, InvalidOperation, struct.error) as exc:
        print(exc, file=sys.stderr)
        return compare.EXIT["invalid"]
    print(compare.digest(payload))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
