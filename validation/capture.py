#!/usr/bin/env python3
## @file capture.py
# @brief Run a pinned offline reference engine and retain per-case evidence.
# @author Watson
"""Capture independent plane calls or all analytic modes from a trusted local Git checkout."""

import argparse
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import tarfile
import tempfile

if __package__:
    from . import compare, plane_inputs
else:
    import compare
    import plane_inputs


## @brief Required call declarations in each trace, in execution order.
MODES = {"plane": ("decoded", "rawPlane", "adjustedPlane"),
         "full": ("decoded", "rawDefault", "crossOff", "forcedThree")}
## @brief GNU Octave package index digest for the datatypes 1.6.3 source archive.
DATATYPES_SHA256 = "08ef9fedda2e637108e92d654c9cc2ede19e595a633c230804eb39c987291b87"
## @brief Only the date parser and its format support are needed by the pinned CDMs.
DATE_MODULES = ("__datetime__.oct", "__ldml__.oct")


## @brief An engine or driver failed after successful input verification.
class CaptureFailed(Exception):
    """The reference executable could not produce a complete capture."""


## @brief Verify fixture bytes and copy only the messages to an isolated engine workspace.
# @param handoff Trusted archive containing the hash pins and original case ordering.
# @param root External checkout containing raw messages and the workbook.
# @param stage Existing temporary directory for materialized inputs.
# @return Map of worksheet row to verified file stem.
def stage_cases(handoff, root, stage):
    manifest = compare.reference_bytes(handoff / "experiments/replay/fixtures.sha256",
                                       compare.MANIFEST_SHA256)
    data = Path("DataFiles/PcTestCaseCDMs")
    target = stage / "sdk" / data
    target.mkdir(parents=True)
    messages = set()
    workbook = False
    for line in manifest.decode().splitlines():
        digest, name = line.split()
        if Path(name).name != name:
            raise ValueError("invalid manifest filename")
        original = compare.reference_bytes(root / data / name, digest)
        if name == "CARA_PcMethod_Test_Conjunctions.xlsx" and not workbook:
            workbook = True
        elif re.fullmatch(r"[a-zA-Z0-9_]+\.cdm", name) and name[:-4] not in messages:
            (target / name).write_bytes(original)
            messages.add(name[:-4])
        else:
            raise ValueError("unexpected or duplicate fixture")
    index = compare.reference_bytes(handoff / "experiments/evidence/replay.csv",
                                    compare.REPLAY_SHA256)
    rows = {}
    for item in csv.DictReader(io.StringIO(index.decode(), newline=""), strict=True):
        if item["target"] == "Pc2D":
            n, key = int(item["sheet_row"]), item["id"]
            if n in rows or key not in messages:
                raise ValueError("duplicate or missing case")
            messages.remove(key)
            rows[n] = key
    if messages or not workbook or set(rows) != set(range(2, 55)):
        raise ValueError("incomplete reference inputs")
    (stage / "cases.txt").write_text("".join(rows[n] + "\n" for n in sorted(rows)))
    return rows


## @brief Stage unmodified MATLAB sources from pinned local objects, including sparse checkouts.
# @param root External Git working tree at the pinned revision.
# @param stage Private temporary workspace for this engine run.
# @return Source path to SHA-256 digest for the staged files.
def stage_sources(root, stage):
    pin = compare.CARA_COMMIT
    if plane_inputs.git_bytes(root, "rev-parse", "--verify", "HEAD").strip() != pin.encode():
        raise ValueError("incorrect CARA revision")
    tree = plane_inputs.git_bytes(root, "ls-tree", "-r", "-z", pin, "--",
                                   "DistributedMatlab", "DataFiles/PcTestCaseCDMs")
    files = {}
    for record in tree.split(b"\0"):
        if not record:
            continue
        meta, path = record.decode().split("\t", 1)
        if not path.endswith(".m") or "/UnitTests/" in path:
            continue
        mode, kind, oid = meta.split()
        if (mode not in ("100644", "100755") or kind != "blob" or ".." in Path(path).parts
                or Path(path).is_absolute() or not re.fullmatch("[a-f0-9]{40}", oid)):
            raise ValueError("unexpected source entry")
        files[path] = oid
    if not files:
        raise ValueError("no reference functions found")
    payload = "".join(oid + "\n" for oid in files.values()).encode("ascii")
    blobs = io.BytesIO(plane_inputs.git_bytes(root, "cat-file", "--batch", payload=payload))
    hashes = {}
    for path, expected in files.items():
        header = blobs.readline().split()
        if len(header) != 3:
            raise compare.ReferenceUnavailable(f"missing local Git object for {path}")
        oid, kind, size = header
        data = blobs.read(int(size))
        actual = hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
        if (oid.decode() != expected or kind != b"blob" or actual != expected
                or blobs.read(1) != b"\n"):
            raise ValueError(f"wrong source bytes for {path}")
        original = root / path
        if original.exists() and original.read_bytes() != data:
            raise ValueError(f"modified reference function {path}")
        destination = stage / "sdk" / path
        destination.parent.mkdir(exist_ok=True, parents=True)
        destination.write_bytes(data)
        hashes[path] = compare.digest(data)
    if blobs.read(1):
        raise ValueError("unexpected trailing Git output")
    return hashes


## @brief Extract one returned probability from an exact trace.
# @param entries Typed binary values from the case TSV.
# @param mode Name of the disk call.
# @return Finite binary64 probability.
def disk(entries, mode):
    kind, value = entries[(mode, "Pc", "1", "1")]
    if kind != "double":
        raise CaptureFailed(f"invalid probability type for {mode}")
    result = struct.unpack(">d", bytes.fromhex(value))[0]
    if not math.isfinite(result) or not 0 <= result <= 1:
        raise CaptureFailed(f"invalid probability for {mode}")
    return result


## @brief Validate engine results and retain all mode statuses, including failed calls.
# @param output Capture directory with one MAT and one TSV per input.
# @param rows Worksheet row to message identifier.
# @param study Plane calls or full analytic selector.
# @return Digests, exceptions, call statuses and a workbook-compatible plane table.
def collect(output, rows, study):
    failures, results, table = {}, {}, []
    for n, key in sorted(rows.items()):
        raw = (output / (key + ".tsv")).read_bytes()
        entries, modes = compare.trace_rows(raw)
        if tuple(modes) != MODES[study]:
            raise CaptureFailed(f"missing or unexpected call in {key}")
        mat = (output / (key + ".mat")).read_bytes()
        if not mat:
            raise CaptureFailed(f"empty capture in {key}")
        results[key] = dict(sheet_row=n, modes=modes, mat_sha256=compare.digest(mat),
                            trace_sha256=compare.digest(raw))
        if any(s != "returned" for s in modes.values()):
            failures[key] = modes
        if study == "plane":
            for mode, target in (("rawPlane", "Pc2D_NoAdj"), ("adjustedPlane", "Pc2D")):
                ok = modes[mode] == "returned"
                table.append((n, key, target, "ok" if ok else modes[mode],
                              repr(disk(entries, mode)) if ok else ""))
    if table:
        with (output / "pc.csv").open("x", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["sheet_row", "id", "target", "status", "disk"])
            writer.writerows(table)
    return dict(cases=results, driver_failures=failures, count=len(results),
                status="driver_failed" if failures else "pass")


## @brief Identify the separately staged diagnostic support without changing the CARA source map.
# @return Immutable package and helper identities for the Octave full profile.
def octave_profile():
    helper = Path(__file__).with_name("octave") / "strlength.m"
    return dict(package="datatypes-1.6.3", archive_sha256=DATATYPES_SHA256,
                strlength_sha256=compare.digest(helper.read_bytes()))


## @brief Build the two verified date modules offline in a temporary, process-local directory.
# @param archive Original datatypes source tarball, verified before extraction or execution.
# @param stage Private capture workspace.
# @return Octave search path and build provenance, separate from the NASA source hashes.
def stage_dates(archive, stage):
    data = compare.reference_bytes(archive, DATATYPES_SHA256)
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as bundle:
        for member in bundle:
            path = Path(member.name)
            if path.is_absolute() or ".." in path.parts or not (member.isfile() or member.isdir()):
                raise ValueError("unexpected datatypes archive entry")
            if member.isfile() and len(path.parts) >= 3 and path.parts[1] in ("src", "inst"):
                target = stage / path
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(bundle.extractfile(member).read())
    package = stage / "datatypes-release-1.6.3"
    src, inst = package / "src", package / "inst"
    if not shutil.which("make") or not shutil.which("mkoctfile"):
        raise compare.ReferenceUnavailable("Octave full study needs make and mkoctfile")
    try:
        subprocess.run(["make", "-j1", *DATE_MODULES], cwd=src, check=True,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    except subprocess.CalledProcessError as error:
        raise CaptureFailed("datatypes build failed: " + error.stdout.decode(errors="replace")) from error
    modules = {}
    for name in DATE_MODULES:
        shutil.copyfile(src / name, inst / name)
        modules[name] = compare.digest((inst / name).read_bytes())
    helper = Path(__file__).with_name("octave") / "strlength.m"
    shutil.copyfile(helper, stage / "strlength.m")
    return inst, dict(octave_profile(), modules=modules)


## @brief Run the trusted external source functions in a fresh MATLAB or Octave process.
# @param args Parsed engine, study, handoff, checkout and destination arguments.
# @return Capture provenance and execution outcomes, without assessing workbook agreement.
def capture(args):
    package = getattr(args, "octave_datatypes", None)
    if package is not None and (args.engine, args.mode) != ("octave", "full"):
        raise ValueError("--octave-datatypes is supported only for Octave full")
    executable = shutil.which("matlab" if args.engine == "matlab" else "octave-cli")
    if not executable:
        raise compare.ReferenceUnavailable(f"{args.engine} executable unavailable")
    output = args.output.resolve()
    if output.exists():
        raise ValueError("output directory already exists")
    with tempfile.TemporaryDirectory() as temporary:
        stage = Path(temporary)
        rows = stage_cases(args.handoff, args.cara, stage)
        functions = stage_sources(args.cara, stage)
        script = Path(__file__).with_name("capture_sdk.m").read_bytes()
        (stage / "capture_sdk.m").write_bytes(script)
        flags = ["-batch"] if args.engine == "matlab" else ["-qf", "--no-history", "--eval"]
        support = {}
        if package is not None:
            path, support["octave_support"] = stage_dates(package, stage)
            flags = ["-qf", "--no-history", "--path", str(path), "--eval"]
        command = [executable, *flags, f"capture_sdk('{args.mode}')"]
        env = dict(os.environ, CONJKIT_CAPTURE=str(output), MATLABPATH="", OCTAVE_PATH="")
        output.mkdir()
        provenance = dict(mode=args.mode, engine=args.engine, cara_commit=compare.CARA_COMMIT,
                          manifest_sha256=compare.MANIFEST_SHA256,
                          replay_sha256=compare.REPLAY_SHA256,
                          source_sha256=functions, driver_sha256=compare.digest(script), **support)
        (output / "sources.json").write_text(json.dumps(provenance, indent=2, sort_keys=True))
        try:
            with (output / "engine.log").open("xb") as log:
                subprocess.run(command, cwd=stage, env=env, stdout=log, stderr=subprocess.STDOUT,
                               check=True)
            runtime = (output / "runtime.txt").read_text().splitlines()
            if len(runtime) < 3 or runtime[0] != args.engine:
                raise CaptureFailed("missing or incorrect runtime identity")
            result = collect(output, rows, args.mode)
        except (OSError, KeyError, ValueError, csv.Error, subprocess.SubprocessError) as exc:
            raise CaptureFailed(f"see {output / 'engine.log'} for details: {exc}") from exc
        result.update(mode=args.mode, engine=args.engine, version=runtime[1], platform=runtime[2],
                      source_count=len(functions), raw_files_verified=54, **support)
        (output / "capture.json").write_text(json.dumps(result, indent=2, sort_keys=True))
        return result


## @brief Capture a verified reference and report failure categories separately.
# @param argv Optional command arguments, defaulting to the script invocation.
# @return Zero for all calls returned, two for invalid input, three for unavailable
# input or engine, four for an exception, skipped call or incomplete capture.
def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--engine", required=True, choices=("matlab", "octave"))
    cli.add_argument("--mode", required=True, choices=tuple(MODES))
    cli.add_argument("--octave-datatypes", type=Path,
                     help="Pinned datatypes 1.6.3 source tarball for a private Octave full run")
    for name in ("handoff", "cara", "output"):
        cli.add_argument("--" + name, type=Path, required=True)
    args = cli.parse_args(argv)
    try:
        report = capture(args)
    except compare.ReferenceUnavailable as exc:
        report = dict(status="reference_unavailable", error=str(exc))
    except CaptureFailed as exc:
        report = dict(status="driver_failed", error=str(exc))
    except (OSError, ValueError, KeyError, csv.Error) as exc:
        report = dict(status="invalid", error=str(exc))
    print(json.dumps(report, sort_keys=True))
    return compare.EXIT[report["status"]]


if __name__ == "__main__":
    raise SystemExit(main())
