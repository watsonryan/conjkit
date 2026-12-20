## @file error_budget.py
# @brief Join authenticated workbook and Octave diagnostics with a per-case independent disk ablation.
# @author Watson
"""Build an offline diagnostic report without changing any equivalence verdict."""
import argparse
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path
import struct

if __package__:
    from . import (capture, compare, moments, native_trace, orbital, parity_141560e as parity,
                   plane_diagnosis, projection, release)
else:
    import capture
    import compare
    import moments
    import native_trace
    import orbital
    import parity_141560e as parity
    import plane_diagnosis
    import projection
    import release


## @brief Authenticate an independently recorded file before parsing any of its fields.
# @param path Source file.
# @param pin SHA-256 retained separately by the operator.
# @return Decoded JSON without duplicate keys.
def read(path, pin):
    raw = compare.reference_bytes(path)
    if compare.digest(raw) != pin:
        raise ValueError(f"digest mismatch for {path.name}")
    return json.loads(raw, object_pairs_hook=parity.unique)


## @brief Match native traces to the original independently verified message inventory.
# @param rows Saved observations.
# @param cases Worksheet mapping from the pinned handoff.
# @param hashes SHA-256 digests of all original CDMs.
# @return Complete, unique observations keyed by worksheet number.
def index(rows, cases, hashes):
    by_row = {r["sheet_row"]: r for r in rows}
    if len(rows) != len(cases) or by_row.keys() != cases.keys():
        raise ValueError("incomplete or duplicate native roster")
    for n, (key, _) in cases.items():
        row = by_row[n]
        if row["id"] != key or row["cdm_sha256"] != hashes[key+".cdm"]:
            raise ValueError(f"native input mismatch on row {n}")
    return by_row


## @brief Compare successive high-precision estimates without losing sub-ULP changes.
# @param before Reference Decimal spelling.
# @param after New Decimal spelling.
# @return Signed and absolute changes, relative magnitude and rounded binary64 diagnostics.
def step(before, after):
    with localcontext() as ctx:
        ctx.prec = 90
        a, b = Decimal(before), Decimal(after)
        if not all(x.is_finite() and 0 <= x <= 1 for x in (a, b)):
            raise ValueError("invalid ablation probability")
        change = b-a
        return dict(signed=str(change), absolute=str(abs(change)),
                    relative=str(abs(change)/a) if a else None,
                    binary64=None if any(x and not float(x) for x in (a, b))
                    else native_trace.physical(float(b), float(a)))


## @brief Express the engine mean and symmetric covariance in the observed native encounter basis.
# @param geometry Native signed means in meters and covariance in square meters.
# @param ablation Measured engine-minus-native shifts from independent basis transport.
# @return Paired signed values and binary64 distances after the basis change.
def aligned(geometry, ablation):
    fields = ("x", "y", "xx", "xy", "yy")
    shifts = ablation["common_mean_difference_m"] + ablation["common_covariance_difference_m2"]
    if len(shifts) != len(fields):
        raise ValueError("missing common-basis observation")
    with localcontext() as ctx:
        ctx.prec = 90
        return {k: native_trace.physical(geometry[k], float(Decimal(geometry[k])+Decimal(s)))
                for k, s in zip(fields, shifts)}


## @brief Compare principal coordinates and integration diagnostics when both calls expose them.
# @param stage Native call stage with geometry or search diagnostics.
# @param mode Exact Octave invocation name.
# @param entries Hash-verified binary engine fields.
# @return Pairwise measurements. Missing engine values remain unknown.
def diagnostics(stage, mode, entries):
    labels = {
        "plane": ("Pc2DInfo", dict(offset_s="dTCA", major="xsigma", minor="ysigma",
                                   abs_major="xmiss", abs_minor="ymiss")),
        "reduced": ("Nc2DInfo", dict(begin_s="Ta", end_s="Tb", peak_s="TQ0min",
                                     sigma_s="SigmaQ0min", lebedev="PcLeb", alternative="PcAlt")),
        "integrated": ("Nc3DInfo", dict(begin_s="Tmin", end_s="Tmax", samples="Neph",
                                        refinements="nrefine", peak_s="TpeakConj"))}
    prefix, names = labels[stage["name"]]
    actual = stage.get("geometry", stage.get("search", {}))
    result = {}
    for key, field in names.items():
        if actual.get(key) is None:
            continue
        raw = "out."+prefix+"."+field
        # Some engines export NaN placeholders for inapplicable optional diagnostics.
        token = entries.get((mode, raw, "1", "1"))
        if token and token[0] == "double" and math.isnan(struct.unpack(">d", bytes.fromhex(token[1]))[0]):
            x = None
        else:
            x = native_trace.scalar(entries, mode, raw)
        if key.startswith("abs_") and x is not None:
            x = abs(x)
        result[key] = dict(native_trace.physical(actual[key], x), field=raw)
    return result


## @brief Bind each profile to its saved summary and recheck the underlying raw captures.
# @param args Handoff and study folders.
# @param summary Authenticated Octave summary.
# @param mode Plane-only or complete selector profile.
# @param cases Independent worksheet mapping.
# @param hashes Independent source inventory.
# @return Native reports by row, binary reference captures and shared provenance.
def profile(args, summary, mode, cases, hashes):
    checklist = summary["checks"][mode]
    doc = read(args.study/("native-"+mode+".json"), checklist["report_sha256"])
    metadata, traces, _ = release.read_capture((args.captures or args.study)/mode, "octave", cases, mode)
    if (doc["schema"] != "conjkit-native-trace-1" or doc["mode"] != mode or
            doc["engine"] != "octave" or doc["cara_commit"] != compare.CARA_COMMIT or
            doc["manifest_sha256"] != compare.MANIFEST_SHA256 or
            doc["workbook_sha256"] != hashes[orbital.generate.WORKBOOK] or
            doc["count"] != len(cases) or checklist["cases"] != len(cases) or
            doc["status"] != checklist["status"] or doc["runtime"] != metadata or
            metadata["status"] != "pass" or checklist["capture"] != "pass"):
        raise ValueError(f"mismatched {mode} trace provenance")
    rows = index(doc.pop("records"), cases, hashes)
    return rows, traces, doc


## @brief Integrate each measured substitution with independent Decimal disk moments.
# @param raw Original verified message.
# @param inputs Independent SI input vector.
# @param plane Matched standalone native observations.
# @param entries Standalone engine capture.
# @param archived Workbook adjusted probability.
# @return Paired error sources in physical units and probability space.
def ablate(raw, inputs, plane, entries, archived):
    native = plane["native"]
    engine_inputs = [native_trace.scalar(entries, "decoded", "inputs", 1, j) for j in range(1, 26)]
    if any(native["decoded"][f"inputs.{j}"] != x for j, x in enumerate(inputs, 1)):
        raise ValueError("unexpected native decode")
    evidence = plane_diagnosis.audit(raw, engine_inputs, native, entries, archived)
    baseline = evidence["independent_mass"]
    si = str(moments.disk(*projection.project(inputs))) if inputs != engine_inputs else baseline
    evidence.update(si_mass=si, decode_change=step(si, baseline))
    for call in native["calls"]:
        stage = call["stages"][0]
        g = stage["geometry"]
        detail = evidence[call["name"]]
        detail["common_basis"] = aligned(g, detail)
        # The native trace calls pc::disk directly. It rejects nonpositive
        # covariance and has no repair option. The engine exposes the flags.
        detail["native_disk_remediated"] = False if stage["success"] else None
        detail["offset"] = native_trace.physical(g["offset_s"], float(detail["engine_offset_s"]))
        detail["principal"] = {
            k: native_trace.physical(g[k], abs(float(value)))
            for k, value in zip(("major", "minor", "abs_major", "abs_minor"),
                                detail["engine_principal_sigma_m"]+detail["engine_principal_mean_m"])}
        detail["minor_eigenvalue"] = native_trace.physical(
            float(detail["engine_minor_m2"]), float(detail["exact_minor_m2"]))
        # Keep the native SI baseline independent from the engine's decoded state.
        detail["native_to_si"] = orbital.measure(stage["pc"], float(si), orbital.TOL[0])
        chain = detail["masses"]
        detail["step_changes"] = {key: step(chain[previous], chain[key])
                                  for previous, key in zip(chain, list(chain)[1:])}
    return evidence


## @brief Join every workbook operation, both decoder lanes and both engine profiles by case.
# @param args Authenticated study, orbital and original input paths.
# @return Diagnostic report with separate reproduction, comparison and release indicators.
def audit(args):
    summary = read(args.study/"summary.json", args.sha256)
    if (summary["engine"] != "octave" or summary["cara_commit"] != compare.CARA_COMMIT or
            summary["diagnostic_only"] is not True):
        raise ValueError("wrong study or engine")
    cases, hashes, refs = orbital.inputs(args)
    workbook = read(args.orbital, args.orbital_sha256)
    matrix = parity.verify(workbook, "si")
    frozen = parity.roster()
    planes, plane_traces, plane_source = profile(args, summary, "plane", cases, hashes)
    full, full_traces, full_source = profile(args, summary, "full", cases, hashes)
    if plane_source["driver_sha256"] != full_source["driver_sha256"]:
        raise ValueError("inconsistent native binaries")
    records = []
    for n, (key, inputs) in sorted(cases.items()):
        raw = compare.reference_bytes(args.fixtures/(key+".cdm"), hashes[key+".cdm"])
        projection_data = ablate(raw, list(inputs), planes[n], plane_traces[n][0], refs[n]["stages"][0])
        calls = {}
        for call in full[n]["native"]["calls"]:
            name = call["name"]
            entries = full_traces[n][0]
            calls[name] = dict(
                stages={stage["name"]: diagnostics(stage, name, entries) for stage in call["stages"]},
                native_disk_remediated=False if call["stages"][0]["success"] else None,
                engine_remediation={field: native_trace.scalar(entries, name, "out."+field)
                                    for field in ("IsPosDef", "IsRemediated", "Pc2DInfo.Remediated")})
        cells = [cell for cell in matrix["cells"] if cell["row"] == n]
        original = frozen[n]["original"].split()
        for cell, bits in zip(cells, original):
            cell["versus_original"] = orbital.measure(
                cell["actual"], struct.unpack(">d", bytes.fromhex(bits))[0], cell["tolerance"])
        records.append(dict(sheet_row=n, id=key, raw=raw.decode("utf-8-sig"), reference=refs[n],
                            workbook=cells, plane=planes[n], full=full[n],
                            ablation=projection_data, diagnostics=calls))
    del matrix["cells"]
    return dict(schema="conjkit-error-budget-1", diagnostic_only=True, matlab_equivalence=None,
                script_sha256=compare.digest(Path(__file__).read_bytes()),
                summary_sha256=args.sha256, orbital_sha256=args.orbital_sha256,
                workbook=matrix, octave=summary["checks"], plane=plane_source,
                full=full_source, count=len(records), records=records)


## @brief Preserve numerical disagreements with exit 1, independent of successful report creation.
# @return Zero requires both comparisons and frozen reproduction. Invalid evidence exits separately.
def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for flag in ("handoff", "fixtures", "orbital", "study", "out"):
        parser.add_argument("--"+flag, type=Path, required=True)
    parser.add_argument("--captures", type=Path)
    parser.add_argument("--sha256", required=True, help="trusted study summary digest")
    parser.add_argument("--orbital-sha256", required=True, help="trusted workbook replay digest")
    args = parser.parse_args()
    try:
        report = audit(args)
        with args.out.open("x") as stream:
            json.dump(report, stream, indent=2, allow_nan=False)
            stream.write("\n")
    except compare.ReferenceUnavailable as exc:
        parser.exit(3, f"{exc}\n")
    except capture.CaptureFailed as exc:
        parser.exit(4, f"{exc}\n")
    except (OSError, ValueError, KeyError, TypeError, ArithmeticError) as exc:
        parser.error(str(exc))
    return int(not (report["workbook"]["numerical_equivalence"] and report["workbook"]["reproduction"]
                    and all(doc["status"] == "pass" for doc in report["octave"].values())))


if __name__ == "__main__":
    raise SystemExit(main())
