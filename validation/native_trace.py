## @file native_trace.py
# @brief Normalize independent C++ and pinned engine observations for an offline trace comparison.
# @author Watson
"""Use observed calls only. Missing methods, flags and execution history stay unknown."""

from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
import math
from pathlib import Path
import re
import struct
import subprocess

if __package__:
    from . import capture, compare, hall_branch, orbital, release
else:
    import capture
    import hall_branch
    import compare
    import orbital
    import release

## @brief Execution order of the three analytical stages.
STAGES = ("plane", "reduced", "integrated")
## @brief Pinned selector result fields in execution order.
FIELDS = ("Pc2D", "Nc2D", "Nc3D")
## @brief Explicit diagnostic requests that are separate from the two engine profiles.
PEAKS = ("reductionOnly", "extended", "finer")
## @brief Physical diagnostics on the projected disk in the native orthonormal basis.
GEOMETRY = ("offset_s", "u1", "u2", "u3", "v1", "v2", "v3", "x", "y", "xx", "xy", "yy",
            "major", "minor", "abs_major", "abs_minor")
## @brief Hall diagnostics in seconds, counts and node totals.
SEARCH = ("peak_s", "sigma_s", "begin_s", "end_s", "segment_start_s", "segment_stop_s",
          "samples", "refinements", "delta", "lebedev", "refined", "alternative")


## @brief Parse one number without accepting silently flushed decimal input.
# @param token Driver decimal or an explicit missing marker.
# @return Finite number or None.
def number(token):
    if token == "-":
        return None
    x = float(token)
    if not math.isfinite(x) or (x == 0 and Decimal(token)):
        raise ValueError("invalid or underflowed trace number")
    return x


## @brief Name a decoded SI vector independently of the external row or column orientation.
# @param output Scalar field map.
# @param name Vector or matrix label.
# @param values Native row-major or normalized engine-order components.
def label(output, name, values):
    for i, x in enumerate(values, 1):
        if x is None or not math.isfinite(x):
            raise ValueError(f"missing or invalid {name} component")
        output[f"{name}.{i}"] = x


## @brief Parse complete native records with strict order, cardinality and eligibility checks.
# @param text Driver response from one CDM.
# @param key Message ID from the verified worksheet.
# @param profile Requested capture mode or special peak diagnostic.
# @return Named decoded SI fields and a list of independent selector or disk calls.
def parse(text, key, profile):
    rows = [line.split() for line in text.splitlines()]
    position = 0

    ## @brief Consume exactly one tagged and correctly sized driver line.
    # @param tag Expected operation.
    # @param size Field count after the tag.
    # @return Ordered payload.
    def read(tag, size):
        nonlocal position
        if (position >= len(rows) or len(rows[position]) != size+1 or rows[position][0] != tag):
            raise ValueError(f"expected {tag} at record {position+1}")
        position += 1
        return rows[position-1][1:]

    ## @brief Test for an optional but nonempty record before consuming it.
    # @param tag Expected diagnostic.
    # @return Whether it is present.
    def next_is(tag):
        return position < len(rows) and rows[position][:1] == [tag]

    identity, epoch, radius = read("decoded", 3)
    if identity != key or not 0 < (number(radius) or 0):
        raise ValueError("wrong decoded identity or radius")
    decoded = dict(HBR=number(radius))
    inputs = [decoded["HBR"]]
    for i, suffix in enumerate(("p", "s"), 1):
        index, *body = read("body", 71)
        if index != str(i):
            raise ValueError("invalid object order")
        v = list(map(number, body))
        if None in v:
            raise ValueError("missing state or covariance")
        inputs.extend(v[:12])
        label(decoded, f"r{i}", v[:3])
        label(decoded, f"v{i}", v[3:6])
        label(decoded, f"RTN{i}", v[6:27])
        covariance = v[27:63]
        if profile == "plane":
            covariance = [covariance[6*j+k] for j in range(3) for k in range(3)]
        label(decoded, f"C{i}", covariance)
        decoded["sig"+suffix] = v[63]
        label(decoded, "Gvec"+suffix, v[64:])
    label(decoded, "inputs", inputs)
    result = dict(id=key, tai_ns=int(epoch), decoded=decoded, calls=[])
    names = PEAKS if profile == "peak" else capture.MODES[profile][1:]
    for name in names:
        call_name, density = read("call", 2)
        if call_name != name or density not in ("0", "1") or (density == "1" and name != "rawDefault"):
            raise ValueError("unexpected native call or density policy")
        stages = STAGES[:1] if profile == "plane" else STAGES
        call = dict(name=name, status="returned", density=density == "1", stages=[],
                    requested=list(stages), attempted=[], code=None, review=None, pc=None)
        result["calls"].append(call)
        if next_is("error"):
            call["status"], = read("error", 1)
            continue
        for ordinal, stage in enumerate(stages):
            tag, reason, method, flags, raw, capped, mass = read("stage", 7)
            if tag != stage:
                raise ValueError("duplicate, reordered or missing analytical stage")
            attempted = reason != "idle"
            success = reason in ("success", "rounded_one")
            if attempted:
                call["attempted"].append(stage)
            actual = dict(name=stage, success=success if attempted else None,
                          attempted=attempted, reason=None if success else reason,
                          code=None if method == "-" else int(method),
                          flags=None if flags == "-" else int(flags),
                          nc=number(raw), capped=number(capped), pc=number(mass),
                          interpretation="single_entry" if ordinal else "disk")
            call["stages"].append(actual)
            if not success:
                if (not re.fullmatch(r"idle|missing|(?:pc|hall|encounter)\.[0-9]+", reason) or
                        [method, flags, raw, capped, mass] != ["-"]*5):
                    raise ValueError("unexpected stage failure")
                continue
            if (orbital.family(actual["code"]) != ordinal+1 or actual["code"] == 36 or
                    (flags != "-" and not re.fullmatch(r"[01]{1,3}", flags)) or
                    actual["capped"] is None or not 0 <= actual["capped"] <= 1):
                raise ValueError("invalid native method, violation or capped value")
            if ordinal == 0:
                if (actual["nc"] is not None or actual["capped"] != actual["pc"] or
                        (actual["pc"] == 1) != (reason == "rounded_one")):
                    raise ValueError("invalid native disk evidence")
                actual["rounded_one"] = reason == "rounded_one"
                values = list(map(number, read("geometry", len(GEOMETRY))))
                if None in values:
                    raise ValueError("incomplete projection")
                actual["geometry"] = dict(zip(GEOMETRY, values))
                continue
            nc = actual["nc"]
            if (nc is None or nc < 0 or actual["capped"] != min(1, nc) or
                    actual["pc"] != (nc if nc <= 1 else None)):
                raise ValueError("inconsistent raw count, cap or single-entry probability")
            values = list(map(number, read("search", len(SEARCH))))
            if None in values[:9]:
                raise ValueError("missing search diagnostics")
            actual["search"] = dict(zip(SEARCH, values))
            if profile == "peak" and ordinal == 2:
                peaks, rates = [], []
                while next_is("peak"):
                    peaks.append(list(map(number, read("peak", 5))))
                while next_is("rate"):
                    rates.append(list(map(number, read("rate", 3))))
                if (not peaks or len(rates) != actual["search"]["samples"] or
                        any(None in row for row in peaks+rates) or
                        any(a[0] >= b[0] for a, b in zip(rates, rates[1:]))):
                    raise ValueError("missing or unordered peak evidence")
                actual.update(peaks=peaks, rates=rates)
        if profile != "plane":
            adopted, review, mass, proxy, value, mask = read("result", 6)
            code = int(adopted)
            index = orbital.family(code)
            call.update(code=code, review=review == "1", pc=number(mass),
                        proxy_code=int(proxy), proxy=number(value))
            if (review not in ("0", "1") or proxy not in ("0", "11", "15") or
                    mask != "".join(str(int(s["attempted"])) for s in call["stages"])+"0" or
                    (index and call["pc"] != call["stages"][index-1]["pc"]) or
                    (not index and call["pc"] is not None)):
                raise ValueError("inconsistent execution, adoption or review")
    if position != len(rows):
        raise ValueError("unexpected trailing records")
    return result


## @brief Execute a fresh native replay for a single message and isolation profile.
# @param driver Compiled orbital executable.
# @param raw Reverified original bytes.
# @param key Exact source message ID.
# @param profile Plane, full or special peak diagnostic.
# @return Validated normalized native records.
def run(driver, raw, key, profile):
    response = subprocess.run([str(driver.resolve()), "--trace", profile], input=raw,
                              capture_output=True, check=True, timeout=300)
    return parse(response.stdout.decode(), key, profile)


## @brief Decode a real scalar while preserving signed zero and rejecting undefined observations.
# @param entries Parsed binary trace entries.
# @param mode Engine call name.
# @param field Full field path.
# @param row One-based matrix row.
# @param column One-based matrix column.
# @return Binary64, logical or missing.
def scalar(entries, mode, field, row=1, column=1):
    item = entries.get((mode, field, str(row), str(column)))
    if item is None:
        return None
    kind, token = item
    if kind == "logical":
        return token == "1"
    x, = struct.unpack(">d", bytes.fromhex(token))
    if kind != "double" or not math.isfinite(x):
        raise ValueError(f"invalid engine observation {mode}.{field}")
    return x


## @brief Recover a measured selector call without substituting policy for missing evidence.
# @param entries Scalar engine payloads.
# @param name Independent operation's exact name.
# @param status Explicit invocation outcome from the engine log.
# @return Comparable selector fields and stage estimates. Unknown fields are None.
def engine_call(entries, name, status):
    plane = name in ("rawPlane", "adjustedPlane")
    forced = name == "forcedThree"
    names = STAGES[:1] if plane else STAGES
    call = dict(name=name, status=status, stages=[], requested=list(names),
                attempted=None, density=False if plane or forced else None,
                code=None, pc=None, review=None)
    if status != "returned":
        return call

    ## @brief Read a scalar from this particular invocation.
    # @param field Engine field path.
    # @return Exact scalar or None.
    def get(field):
        return scalar(entries, name, field)

    ## @brief Preserve exact method identifiers in tenths without rounding arbitrary codes.
    # @param field Method metadata from PcMultiStep.
    # @return Integral code in tenths or missing.
    def method(field):
        value = get(field)
        if value is None:
            return None
        for code in (10, 11, 15, 20, 25, 26, 30, 35, 36):
            if value == code/10:
                return code
        raise ValueError("unsupported engine method")

    automatic = not plane and not forced
    maximum = method("out.PcMethodMax") if automatic else None
    if automatic:
        call.update(code=method("out.PcMethodNum"), pc=get("Pc"),
                    density=get("out.covXcorr.Processing"), maximum=maximum)
    if plane:
        call["attempted"] = ["plane"]
    for i, tag in enumerate(names):
        field = "Pc" if plane else FIELDS[i] if forced else "out."+FIELDS[i]
        info = "out."+FIELDS[i]+"Info."
        attempted = True if not automatic else None
        if automatic and maximum is not None:
            # The pinned analytical selector is sequential. These flags describe reachability,
            # not an independently observed execution order.
            attempted = maximum >= (i+1)*10
        converged = get(info+"Converged") if automatic and i else None
        if converged is not None:
            attempted = True
        # Inactive output slots in PcMultiStep are initialized to NaN. Do not import those
        # as numerical observations. Any active, nominally successful NaN is invalid.
        value = None if attempted is False or converged is False else get(field)
        if value is not None and (type(value) is not float or not 0 <= value <= 1):
            raise ValueError(f"out of range engine response {name}.{field}")
        if value is not None:
            attempted = True
        branch = 10 if i == 0 and attempted else None
        bits = None
        if automatic and attempted:
            prefix = info+"Violations." if i else "out.Pc2DViolations."
            flags = [get(prefix+bit) for bit in ("Inaccurate", "Offset", "Extended")]
            if None not in flags:
                if any(x not in (0, 1) for x in flags):
                    raise ValueError("invalid engine violation bits")
                bits = sum(int(x)*factor for x, factor in zip(flags, (100, 10, 1)))
            if i == 1:
                # Diagnostic prediction is never an observed method identifier.
                if converged is True:
                    call["reduction_profile"] = hall_branch.captured(get)
                variant = get(info+"Pcmethod")
                if variant == 0 and converged is False:
                    branch = None
                elif variant is not None:
                    branch = {1: 26, 2: 20, 3: 25}.get(variant)
                    if branch is None:
                        raise ValueError("unknown pinned reduction variant")
                elif call["code"] in (20, 25, 26):
                    branch = call["code"]
            if i == 2 and call["code"] in (30, 35):
                branch = call["code"]
        # PcMultiStep can reset PcMethodMax to 3.5 for an extended search even when
        # the large-radius correction replaces the reported integral with the reduction.
        replacement = get(info+"Use2DNcForLargeHBREstimate") if i == 2 and automatic else None
        if replacement is not None and (type(replacement) is not float or replacement not in (1, 2)):
            raise ValueError("invalid engine substitution marker")
        nc = None
        if i == 2 and (call["code"] == 36 or replacement is not None):
            if value is not None and value != call["stages"][1]["capped"]:
                raise ValueError("inconsistent engine substitution")
            call["substitution"] = value
            value = branch = None
        elif i and value is not None:
            # The pinned Hall functions return min(1, Nc). Only the selected diagnostic
            # can resolve a saturated count. The three-output wrapper omits diagnostics.
            if automatic and i == 2:
                nc = get(info+"Nc")
            elif automatic and branch in (20, 25, 26):
                nc = get(info+("PcCP" if branch == 26 else "PcUS"))
            if nc is None:
                nc = value if value < 1 else None
            elif type(nc) is not float or nc < 0 or min(1., nc) != value:
                raise ValueError(f"inconsistent engine count {name}.{field}")
        call["stages"].append(dict(
            name=tag, code=branch, attempted=attempted, flags=bits,
            success=True if value is not None else converged,
            reason="not_converged" if converged is False else None,
            nc=nc, capped=value,
            pc=None if i else value, interpretation=None if i else "disk"))
    return call


## @brief Map source SI values into scalar labels independent of matrix storage layout.
# @param entries Verified external scalar capture.
# @param profile Plane or full.
# @return Ordered input fields that the engine actually exposed.
def decoded_fields(entries, profile):
    result = {}
    if profile == "plane":
        label(result, "inputs", [scalar(entries, "decoded", "inputs", 1, j) for j in range(1, 26)])
    else:
        result["HBR"] = scalar(entries, "decoded", "HBR")
        for i, suffix in enumerate(("p", "s"), 1):
            for key, path, count in ((f"r{i}", f"r{i}", 3), (f"v{i}", f"v{i}", 3),
                                     ("Gvec"+suffix, "params.covXcorr.Gvec"+suffix, 6)):
                vector = [scalar(entries, "decoded", path, 1, j) for j in range(1, count+1)]
                if vector[1] is None:
                    vector = [scalar(entries, "decoded", path, j, 1) for j in range(1, count+1)]
                for j, v in enumerate(vector, 1):
                    result[f"{key}.{j}"] = v
            result["sig"+suffix] = scalar(entries, "decoded", "params.covXcorr.sig"+suffix)
    size = 3 if profile == "plane" else 6
    for key in ("C1", "C2"):
        for i in range(size):
            for j in range(size):
                result[f"{key}.{i*size+j+1}"] = scalar(entries, "decoded", key, i+1, j+1)
    return result


## @brief Compare categorical and numerical records in one invocation, with tri-state evidence.
# @param actual Native call.
# @param reference Normalized engine call, including its return status.
# @return Independent method and numerical checks with a fail, unknown or pass outcome.
def compare_call(actual, reference):
    name = actual["name"]
    plane = name in ("rawPlane", "adjustedPlane")
    if reference["name"] != name:
        raise ValueError("different calls")
    if actual["status"] != "returned" or reference["status"] != "returned":
        return dict(name=name, status="driver_failed", actual=actual["status"],
                    reference=reference["status"])
    stages = STAGES[:1] if plane else STAGES
    for call in (actual, reference):
        if [row["name"] for row in call["stages"]] != list(stages):
            raise ValueError("duplicate, reordered or missing stage")
    results = []
    checks = []

    ## @brief Score a categorical field only when the oracle measured it.
    # @param a Native observation.
    # @param b Reference observation.
    # @param keys Shared categorical names.
    # @return Per-field tri-state comparisons.
    def categories(a, b, keys):
        out = {key: None if b.get(key) is None else a.get(key) == b[key] for key in keys}
        checks.extend(out.values())
        return out

    ## @brief Apply both the stage-relative contract and each inclusive policy decision.
    # @param a Native estimate.
    # @param b Engine estimate.
    # @param index Zero-based stage number.
    # @param reason Optional native failure reason.
    # @return Full numerical comparison.
    def numerical(a, b, index, reason=None):
        out = orbital.measure(a, b, orbital.TOL[index], reason)
        checks.extend((out["within"], out["decisions_match"]))
        return out

    basic = ("requested", "attempted", "density")
    call_checks = categories(actual, reference, basic if plane else basic+("code", "review"))
    profile = reference.get("reduction_profile")
    if profile and profile["code"] and reference["stages"][1]["code"] is not None:
        call_checks["pinned_reduction"] = profile["code"] == reference["stages"][1]["code"]
        checks.append(call_checks["pinned_reduction"])
    adopted = None
    if not plane:
        code = reference["code"]
        if code in (11, 15):
            checks.append(False)
        elif code:
            adopted = numerical(actual["pc"], reference["pc"], orbital.family(code)-1)
        else:
            checks.append(None)
    for i, (a, b) in enumerate(zip(actual["stages"], reference["stages"])):
        result = dict(name=a["name"], checks=categories(a, b, ("attempted",)))
        results.append(result)
        if b["attempted"] is False:
            continue
        keys = ("success", "code", "interpretation")
        if not plane:
            keys += ("flags",)
        if b["success"] is False:
            keys += ("reason",)
        result["checks"].update(categories(a, b, keys))
        for key in (("nc", "capped", "pc") if i else ("pc",)):
            result[key] = numerical(a.get(key), b.get(key), i, a.get("reason"))
    return dict(name=name, checks=call_checks, adopted=adopted, stages=results,
                status="fail" if False in checks else "unknown" if None in checks else "pass")


## @brief Compare signed, dimensional quantities without implying an arbitrary common tolerance.
# @param actual Native decoded value.
# @param expected Source decoder's corresponding SI scalar.
# @return Exact bit evidence and dimensional differences, or explicit unknown.
def physical(actual, expected):
    out = dict(actual=actual, reference=expected, identical=None)
    if expected is not None:
        bits = [struct.pack(">d", x).hex() for x in (expected, actual)]
        out.update(compare.bit_metrics(*bits), identical=bits[0] == bits[1])
    return out


## @brief Preserve separately hashed captures, typed failures, and all observations per case.
# @param args Validated CLI paths and execution options.
# @return Complete JSON-ready comparison or an explicit unavailable-reference report.
def audit(args):
    if not 1 <= args.workers <= 64:
        raise ValueError("invalid worker count")
    cases, digests, refs = orbital.inputs(args)
    profile = args.mode
    try:
        metadata, traces, data = release.read_capture(args.reference, args.engine, cases, profile)
        if profile == "plane" and metadata["status"] == "pass":
            tables = {name: compare.pc_rows(data, {key for key, _ in cases.values()}, selected=name)
                      for name, _, _ in release.TARGETS}
            for n, (key, _) in cases.items():
                for target, _, mode in release.TARGETS:
                    if tables[target][key] != (n, capture.disk(traces[n][0], mode)):
                        raise ValueError(f"engine CSV and trace differ at row {n}, {mode}")
    except compare.ReferenceUnavailable as error:
        if args.reference.is_dir() and (args.reference/"capture.json").is_file():
            raise ValueError("incomplete reference capture") from error
        metadata, traces = dict(status="reference_unavailable", error=str(error)), {}
    except (KeyError, TypeError, capture.CaptureFailed) as error:
        raise ValueError(f"invalid capture: {error}") from error

    ## @brief Execute all modes independently for one row using the original message bytes.
    # @param n Verified worksheet number.
    # @return Native and engine calls plus separate comparisons and input provenance.
    def evaluate(n):
        key = cases[n][0]
        digest = digests[key+".cdm"]
        raw = compare.reference_bytes(args.fixtures/(key+".cdm"), digest)
        native = run(args.driver, raw, key, profile)
        row = dict(sheet_row=n, id=key, cdm_sha256=digest, native=native,
                   reference=None, checks=[], decoded={})
        if not traces:
            return row
        entries, states = traces[n]
        decoded = decoded_fields(entries, profile) if states["decoded"] == "returned" else {}
        if profile == "plane" and all(s == "returned" for s in states.values()):
            if {k: v[0] for k, v in entries.items()} != release.plane_schema():
                raise ValueError("incomplete plane capture")
            for mode, field, r, c in entries:
                if field != "-":
                    scalar(entries, mode, field, int(r), int(c))
        calls = [engine_call(entries, name, states[name]) for name in capture.MODES[profile][1:]]
        row.update(reference=dict(decoded=decoded, calls=calls, states=states),
                   decoded={k: physical(native["decoded"][k], x) for k, x in decoded.items()},
                   checks=[compare_call(a, b) for a, b in zip(native["calls"], calls)])
        if profile == "plane" and n in (8, 46) and all(s == "returned" for s in states.values()):
            if __package__:
                from . import plane_diagnosis
            else:
                import plane_diagnosis
            row["projection"] = plane_diagnosis.audit(raw, cases[n][1], native, entries,
                                                       refs[n]["stages"][0])
        return row

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        records = list(pool.map(evaluate, sorted(cases)))
    results = {}
    for i, name in enumerate(capture.MODES[profile][1:]):
        calls = [row["checks"][i] for row in records if row["checks"]]
        results[name] = {k: [row["sheet_row"] for row in records if row["checks"] and
                             row["checks"][i]["status"] == k]
                         for k in ("pass", "fail", "unknown", "driver_failed")}
        results[name]["stages_within"] = {
            stage: sum(r.get("pc" if not j else "nc", {}).get("within") is True
                       for call in calls for r in call.get("stages", []) if r["name"] == stage)
            for j, stage in enumerate(STAGES[:1] if profile == "plane" else STAGES)}
    status = metadata["status"]
    if any(call["status"] != "returned" for row in records for call in row["native"]["calls"]):
        status = "driver_failed"
    if status == "pass":
        if any(v["fail"] for v in results.values()):
            status = "fail"
        elif any(v["unknown"] for v in results.values()):
            status = "reference_unavailable"
        elif any(field["identical"] is not True for row in records for field in row["decoded"].values()):
            status = "fail"
    source = Path(__file__).parent
    scripts = ("compare.py", "native_trace.py", "orbital.py", "orbital.cpp", "orbital_trace.hpp",
               "capture.py", "capture_sdk.m", "hall_branch.py", "plane_diagnosis.py",
               "moments.py", "projection.py", "release.py", "generate.py")
    return dict(schema="conjkit-native-trace-1", status=status, mode=profile,
                engine=args.engine, diagnostic_only=args.engine == "octave",
                cara_commit=compare.CARA_COMMIT, manifest_sha256=compare.MANIFEST_SHA256,
                replay_sha256=compare.REPLAY_SHA256, workbook_sha256=digests[orbital.generate.WORKBOOK],
                source_sha256={name: compare.digest((source/name).read_bytes()) for name in scripts},
                driver_sha256=compare.digest(args.driver.read_bytes()), offset_s=37,
                count=len(records), runtime=metadata, calls=results, records=records)
