#!/usr/bin/env python3
## @file saved_study.py
# @brief Print a verified conjkit.run/v1 study without native code or new calculations.
# @author Watson
"""Render a previously recorded plane or supplied-trajectory study offline."""
import argparse
import base64
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import hashlib
from html import escape
import io
import json
import math
from pathlib import Path
import re
import sys
import tempfile

import view
import campaign_figure
import plane_figure
from matplotlib.backends.backend_pdf import PdfPages


## @brief The complete payload roster protected by the separately trusted checksum file.
PAYLOADS = {"manifest.json", "inventory.json", "results.jsonl", "coverage.json", "assessment.json"}


## @brief Plane adapters in the v1 producer that run once per qualified local visit.
LOCAL = {"conjkit.pc.disk", "conjkit.pc.principal_circle", "conjkit.pc.elrod",
         "conjkit.pc.principal_equal_area_square", "conjkit.pc.principal_square",
         "conjkit.pc.foster.circle", "conjkit.pc.foster.square", "conjkit.pc.foster.equal_area_square",
         "conjkit.sampling.disk", "conjkit.scaling.global_bound"}


## @brief Enforce saved-record invariants even when Python assertions are disabled.
# @param valid True when this check is satisfied.
# @param message Explanation for a rejected record.
def require(valid, message):
    if not valid:
        raise ValueError(message)


## @brief Accept only unique JSON keys.
# @param pairs Parsed name/value pairs.
# @return Unambiguous object.
def unique(pairs):
    value = dict(pairs)
    require(len(value) == len(pairs), "duplicate JSON member")
    return value


## @brief Reject nonfinite JSON numbers including decimal exponent overflow.
# @param text JSON token.
# @return Finite binary64 value.
def finite(text):
    value = float(text)
    require(math.isfinite(value), "nonfinite saved value")
    return value


## @brief Decode one immutable UTF-8 object.
# @param raw Original byte string.
# @return JSON object.
def parse(raw):
    obj = json.loads(raw.decode("utf-8"), object_pairs_hook=unique, parse_float=finite, parse_constant=finite)
    require(isinstance(obj, dict), "expected JSON object")
    return obj


## @brief Hash exactly the supplied bytes.
# @param raw Byte sequence.
# @return Lowercase SHA-256 digest.
def digest(raw):
    return hashlib.sha256(raw).hexdigest()


## @brief Match the native string and integer arrays used in storage identity.
# @param values Sequence without floating-point numbers.
# @return Compact UTF-8 JSON text.
def compact(values):
    return json.dumps(values, ensure_ascii=False, separators=(",", ":"))


## @brief Enforce an exact signed integer TAI nanosecond timestamp on JSON boundaries.
# @param value Timestamp supplied as a decimal string.
# @return Exact number of nanoseconds.
def timestamp(value):
    require(isinstance(value, str) and re.fullmatch(r"-?(?:0|[1-9][0-9]*)", value)
            and -(2**63) <= int(value) < 2**63, "invalid TAI timestamp")
    return int(value)


## @brief Read a source's exact creation, receipt and expiry instants.
# @param row Product or archive record.
# @return Ordered integer TAI nanosecond timestamps.
def clock_times(row):
    return tuple(timestamp(row.get(field)) for field in ("created_ns", "received_ns", "expires_ns"))


## @brief Reconcile all pinned campaign inputs at both the fixed cutoff and the assessment epoch.
# @param manifest Saved model, input hashes and original policy pin.
# @param instant Exact TAI nanoseconds of the recorded assessment.
def verify_archive(manifest, instant):
    model = manifest["resolved"]
    clocks = model.get("archive_clocks")
    require(isinstance(clocks, list) and isinstance(manifest.get("inputs"), dict), "missing archive roster")
    cutoff = timestamp(model.get("cutoff_ns"))
    pins = manifest["inputs"].copy()
    require(all(path and isinstance(sha, str) and re.fullmatch("[0-9a-f]{64}", sha)
                for path, sha in pins.items()), "invalid input pin")

    # A product may be reused by several scenarios. Each pinned path needs exactly one clock.
    uses = Counter([("catalog", model.get("catalog_source")), ("offsets", model.get("offset_source"))])
    uses.update(("product", p.get("source")) for p in model["products"])
    uses.update(("maneuver", s.get("history")) for s in model["scenarios"] if s["role"] != "nominal")
    if "roster_source" in model:
        uses["roster", model["roster_source"]] += 1
    mode = model.get("workflow", "pre_execution")
    require(mode in ("pre_execution", "post_execution", "historical_replay"), "unknown workflow")
    scenarios, flown = {}, set()
    for s in model["scenarios"]:
        name, role, parent = s["id"], s["role"], s["parent"]
        require(name not in scenarios and role in ("nominal", "candidate", "dispersion", "reconstruction")
                and (role == "nominal" and not parent and not scenarios or parent in scenarios and
                     role != "nominal" and scenarios[parent]["role"] ==
                     ("nominal" if role == "candidate" else "candidate")), "invalid scenario lineage")
        scenarios[name] = s
        require(("execution" in s) == (role == "reconstruction"), "invalid execution evidence")
        if role != "reconstruction":
            continue
        require(mode != "pre_execution", "execution in planning workflow")
        link = s["execution"]
        command, obj = link["command_id"], link["object_id"]
        require(isinstance(command, str) and re.fullmatch("[1-9][0-9]{0,19}", command)
                and int(command) < 2**64 and obj not in flown, "invalid command")
        flown.add(obj)
        parent_arcs = [p for p in model["products"] if p["scenario"] == parent and p["id"] == obj]
        arcs = [p for p in model["products"] if p["scenario"] == name]
        require(len(parent_arcs) == len(arcs) == 1 and arcs[0]["id"] == obj
                and int(arcs[0]["revision"]) > int(parent_arcs[0]["revision"])
                and link["plan"] == scenarios[parent]["history"], "unlinked reconstruction")
        epoch = timestamp(link["epoch_ns"])
        require(timestamp(parent_arcs[0]["received_ns"]) <= epoch <= timestamp(model["duties"][0]["begin_ns"])
                and epoch <= timestamp(link["created_ns"]) <= timestamp(arcs[0]["created_ns"])
                and timestamp(link["received_ns"]) <= timestamp(arcs[0]["received_ns"]),
                "invalid execution chronology")
        uses["measurement", link["measurement"]] += 1
    require(mode != "post_execution" or flown, "post-execution workflow missing measurement")
    counts, recorded = Counter(), {}
    fields = {"path", "kind", "source", "created_ns", "received_ns", "expires_ns"}
    for clock in clocks:
        require(isinstance(clock, dict) and set(clock) == fields, "invalid archive fields")
        path, kind, source = clock["path"], clock["kind"], clock["source"]
        require(isinstance(path, str) and path in pins and pins.pop(path) == source, "unmatched archive pin")
        require(isinstance(kind, str) and counts[kind, source] < uses[kind, source], "unexpected archive role")
        counts[kind, source] += 1
        times = clock_times(clock)
        require(recorded.setdefault(source, (kind, times)) == (kind, times), "conflicting source clocks")
        created, received, expires = times
        require(created <= received <= cutoff < expires and received <= instant < expires,
                "archive unavailable at cutoff or assessment for "+path)
    require(counts.keys() == uses.keys(), "incomplete archive roles")
    require(all(recorded[p["source"]] == ("product", clock_times(p)) for p in model["products"]),
            "inconsistent product clocks")
    for s in scenarios.values():
        if "execution" in s:
            e = s["execution"]
            require(recorded[e["measurement"]] == ("measurement", clock_times(e))
                    and timestamp(e["epoch_ns"]) <= recorded[s["history"]][1][0],
                    "inconsistent measurement clocks")
    policy = manifest["policy_sha256"]
    require(not pins if policy is None else list(pins.values()) == [policy] and policy not in recorded,
            "unmatched input or original policy pin")


## @brief Verify the recorded diagnostic comparison roster without running an estimator.
# @param run Authenticated inputs, keyed scientific rows and the separate policy record.
def verify_policy(run):
    manifest, assessment = run["manifest"], run["assessment"]
    model = manifest["resolved"]
    campaign = model["source"] == "supplied_ephemerides"
    require("comparison_scope" not in model or model["comparison_scope"] == "variance_floor",
            "unknown comparison scope")
    epoch = assessment["as_of_ns"]
    if campaign:
        verify_archive(manifest, timestamp(epoch))
    else:
        require(epoch is None and {"archive_clocks", "catalog_source", "offset_source"}.isdisjoint(model),
                "a plane has no archive or assessment clock")
    if assessment["status"] == "not_requested":
        require(manifest["policy_sha256"] is None and set(assessment) == {"as_of_ns", "clearance", "status"},
                "unexplained missing assessment")
        return
    fields = {"as_of_ns", "clearance", "status", "comparisons", "policy_text", "policy_sha256"}
    require(campaign and assessment["status"] == "diagnostic" and set(assessment) == fields,
            "incomplete assessment or policy text")
    # A later reassessment can legitimately use a different policy from the original manifest.
    raw = assessment["policy_text"].encode("utf-8")
    require(digest(raw) == assessment["policy_sha256"], "assessment policy digest mismatch")
    policy = parse(raw)
    require(set(policy) == {"mode", "schema", "directions", "cuts"} and policy["mode"] == "diagnostic"
            and policy["schema"] == "conjkit.policy/v1" and sorted(policy["directions"]) == ["planning", "post"],
            "invalid diagnostic policy")
    cuts = policy["cuts"]
    require(isinstance(cuts, list) and cuts and all(type(t) in (int, float) and 0 < t <= 1 for t in cuts)
            and len(set(cuts)) == len(cuts), "invalid policy cuts")
    rows = {r["key"]: r for r in run["rows"]}
    comparisons = assessment["comparisons"]
    require(len(comparisons) == len(cuts)*len(rows), "incomplete comparison inventory")
    circles = {"conjkit.pc.disk", "conjkit.pc.principal_circle", "conjkit.pc.elrod", "conjkit.pc.foster.circle"}
    groups, sides, seen = {}, defaultdict(set), set()
    for c in comparisons:
        key, cut = c["key"], c["cut"]
        require(type(cut) in (int, float) and cut in cuts and key in rows and (key, cut) not in seen,
                "unexpected policy comparison")
        seen.add((key, cut))
        row = rows[key]
        point = row["quantity"] == "plane_pc" and row["value"] is not None
        side = row["value"] >= cut if point else None
        require(c["point_at_or_above"] is side and c["review"] is True and
                c["planning"] == c["post"] == "unknown", "contradictory policy comparison")
        if point and row["method"] in circles:
            floor = 0.
            if "comparison_scope" in model:
                settings = model["requests"][row["ordinal"]]["options"]
                floor = settings.get("minimum_variance_m2", 0.)
                require(type(floor) in (float, int) and math.isfinite(floor) and floor >= 0,
                        "invalid variance floor")
            audit = row.get("covariance")
            if audit and audit["remediated"]:
                floor = audit["floor_m2"]
                require(type(floor) in (float, int) and math.isfinite(floor) and floor > 0,
                        "invalid applied variance floor")
            group = row["scenario"], row["primary"], row["secondary"], row["visit"], floor, cut
            groups[key, cut] = group
            sides[group].add(side)
    for c in comparisons:
        group = groups.get((c["key"], c["cut"]))
        disagree = group is not None and len(sides[group]) > 1
        reason = ("disagreement" if disagree else "no_overlap_enclosure"
                  if c["point_at_or_above"] is None else "point_only")
        require(c["disagreement"] is disagree and c["reason"] == reason, "inconsistent review evidence")


## @brief Check continuous saved time support and reconcile the published entry-count accumulator.
# @param row Original result including each retained segment and boundary.
def verify_intervals(row):
    computed = row["status"] == "computed"
    count = row["quantity"] == "expected_inward_entries"
    if not count or "segments" not in row:
        require(row["intervals"] == row["missing"] == 0 and not (count and computed)
                and "segments" not in row and "transitions" not in row, "inconsistent interval support")
        return
    require(row["segments"] and len(row["segments"]) == row["intervals"], "missing segments")
    start, end = timestamp(row["begin_ns"]), timestamp(row["end_ns"])
    cursor, gaps, total, residual = start, 0, 0., 0.
    for segment in row["segments"]:
        require(timestamp(segment["begin_ns"]) == cursor < timestamp(segment["end_ns"]),
                "gap or overlap in interval support")
        cursor = timestamp(segment["end_ns"])
        value, code = segment["count"], segment["status_code"]
        # ephemeris_pc::Status::integrated is the only v1 code with a count.
        require(type(code) is int and 0 <= code <= 16 and
                (code == 9) == (value is not None), "segment status contradicts count")
        if code in (15, 16) or "covariance_mismatch" in segment:
            sides = segment.get("covariance_mismatch")
            require(value is None and isinstance(sides, list) and len(sides) == 2 and
                    all(type(s) is bool for s in sides) and any(sides), "invalid covariance mismatch")
        if value is None:
            gaps += 1
            continue
        require(type(value) in (float, int) and 0 <= value < math.inf, "invalid segment count")
        increment = value-residual
        updated = total+increment
        residual, total = (updated-total)-increment, updated
    continuous = True
    for jump in row["transitions"]:
        code = jump["status_code"]
        require(type(code) is int and 0 <= code <= 9 and start <= timestamp(jump["epoch_ns"]) <= end,
                "invalid transition")
        continuous &= code in (0, 1)  # Verified or compatible one-sided limits.
    require(cursor == end and gaps == row["missing"] and computed == (not gaps and continuous)
            and (not computed or row["value"] == total), "inconsistent entry count or interval support")


## @brief Count closed-interval matches by sorted endpoints without rerunning closest approach.
# @param intervals Recorded visits for one ordered pair.
# @param other Recorded visits under the other authorized scenario.
# @return Number of overlaps on each row in the first set.
def overlaps(intervals, other):
    starts = sorted(a for a, _ in other)
    ends = sorted(b for _, b in other)
    return [bisect_right(starts, hi)-bisect_left(ends, lo) for lo, hi in intervals]


## @brief Check visit brackets and whether scenario changes agree with their supplied parent.
# @param geometry Ordered native campaign geometry rows.
def verify_visits(geometry):
    previous = {}
    has_support = None
    for row in geometry:
        start, end = timestamp(row["begin_ns"]), timestamp(row["end_ns"])
        a, b, name = row["primary"], row["secondary"], row["scenario"]
        key = name, a, b
        require(start < end and a and b and a != b and name and key not in previous, "invalid visit identity")
        visits, support = [], []
        eligible = row["status"] == "computed"
        for v in row["visits"]:
            lo, hi = timestamp(v["begin_ns"]), timestamp(v["end_ns"])
            require(type(v["confirmed"]) is bool and start <= lo <= hi <= end and
                    (not visits or visits[-1][0] <= lo), "out-of-scope or unordered visit")
            if v["minimum_lo_ns"] is not None or v["minimum_hi_ns"] is not None:
                left, right = timestamp(v["minimum_lo_ns"]), timestamp(v["minimum_hi_ns"])
                require(start <= left <= right <= end and left <= hi and lo <= right, "invalid minimum bracket")
            present = "inside_lo_ns" in v
            require(present == ("inside_hi_ns" in v) and has_support in (None, present),
                    "inconsistent contact support fields")
            has_support = present
            # Recheck pre-support v1 counts by their original outer-bracket convention.
            core = None if present else (lo, hi)
            if present and (v["inside_lo_ns"] is not None or v["inside_hi_ns"] is not None):
                left, right = timestamp(v["inside_lo_ns"]), timestamp(v["inside_hi_ns"])
                require(v["confirmed"] and lo <= left <= right <= hi, "invalid confirmed contact support")
                core = (left, right)
            eligible &= v["confirmed"] and (not visits or visits[-1][1] <= hi)
            visits.append((lo, hi))
            support.append(core)
        associated, introduced, removed = False, 0, 0
        if row["parent"]:
            parent = row["parent"], a, b
            require(parent in previous, "missing visit parent")
            prior = previous[parent]
            if prior is not None and eligible:
                earlier, cores = prior
                new, old = overlaps(visits, earlier), overlaps(earlier, visits)
                associated = all(n <= 1 for n in new+old)
                if associated:
                    # Unique overlaps of sorted intervals pair in chronological order.
                    lefts = [x for x, n in zip(cores, old) if n]
                    rights = [x for x, n in zip(support, new) if n]
                    associated = len(lefts) == len(rights) and all(
                        u is not None and v is not None and u[0] <= v[1] and v[0] <= u[1]
                        for u, v in zip(lefts, rights))
                if associated:
                    introduced, removed = new.count(0), old.count(0)
        require(row["associated"] is associated and row["introduced"] == introduced and
                row["removed"] == removed, "inconsistent visit changes")
        previous[key] = (visits, support) if eligible else None


## @brief Verify configuration binding, duties, row identities and completion independently of file order.
# @param run Authenticated records.
def reconcile(run):
    manifest, inventory = run["manifest"], run["inventory"]
    coverage, assessment, rows = run["coverage"], run["assessment"], run["rows"]
    config, model = manifest["configuration_sha256"], manifest["resolved"]
    require(manifest["schema"] == "conjkit.run/v1" and inventory["schema"] == "conjkit.inventory/v1"
            and inventory["configuration_sha256"] == config, "unsupported or inconsistent v1 configuration")
    require(assessment["clearance"] is False, "study cannot grant clearance")
    requests, duties = model["requests"], model["duties"]
    plane = model["source"] == "encounter_plane"
    require(model["source"] in ("encounter_plane", "supplied_ephemerides") and
            plane == (not duties) and requests and len(requests) == manifest["request_count"] and
            len(duties) == len(coverage["geometry"]) == manifest["pair_duties"], "duty roster mismatch")
    verify_visits(coverage["geometry"])
    geometry = {}
    missing = 0
    for d, g in zip(duties, coverage["geometry"]):
        pair = d["pair_digest"]
        require(pair not in geometry and all(g[k] == v for k, v in d.items()), "geometry identity mismatch")
        geometry[pair] = g
        missing += g["status"] != "computed" or bool(g["parent"] and not g["associated"])
    statuses = {"computed", "reference_only", "unsupported_method", "unsupported_dependence",
                "outside_validity", "invalid_trajectory", "missing_state", "missing_covariance",
                "invalid_transition", "unresolved_geometry", "unresolved_minimum", "rate_failure",
                "unavailable_plane", "calculation_failure", "missing_velocity_covariance"}
    quantities = {"conjkit.ephemeris_pc.evaluate": "expected_inward_entries",
                  "conjkit.scaling.global_bound": "upper_bound", "conjkit.sampling.disk": "sample_fraction"}
    keys = {r["key"] for r in rows}
    require(len(rows) == len(keys) == len(inventory["keys"]) == inventory["attempts"] == coverage["attempts"]
            and keys == set(inventory["keys"]), "invalid attempt inventory")
    found, required = set(), 0
    for row in rows:
        ordinal, visit = row["ordinal"], row["visit"]
        require(type(ordinal) is int and 0 <= ordinal < len(requests), "invalid request ordinal")
        denied = row["method"] not in LOCAL and (plane or row["method"] != "conjkit.ephemeris_pc.evaluate")
        kind = "unavailable" if denied else quantities.get(row["method"], "plane_pc")
        require(row["status"] in statuses and row["stage"] == "comparison" and row["adopted"] is False and
                row["quantity"] == kind, "inconsistent result status or scope")
        require(denied == (row["status"] in ("reference_only", "unsupported_method"))
                and (not denied or not row["required"]), "unavailable method must be an optional denial")
        require(type(row["required"]) is bool and row["units"] == (
                "entries" if row["quantity"] == "expected_inward_entries" else "dimensionless"),
                "inconsistent quantity or units")
        request = requests[ordinal]
        pair = row.get("pair_digest")
        require(all(row[k] == request[k] for k in ("method", "revision", "required"))
                and row["clearance"] is False and row["kind"] == ("plane" if plane else "campaign"),
                "invalid method or authority")
        if plane:
            require(pair is None and visit is None and row["domain"] == "encounter_plane"
                    and row["primary"] == row["secondary"] == row["scenario"] == "", "plane scope")
        else:
            require(pair in geometry and all(row[k] == geometry[pair][k] for k in (
                "primary", "secondary", "scenario", "parent", "primary_revision", "secondary_revision",
                "begin_ns", "end_ns")), "substituted pair")
            if visit is not None:
                require(type(visit) is int and 0 <= visit < len(geometry[pair]["visits"])
                        and row["domain"] == "qualified_local_minimum", "visit mismatch")
            else:
                require(row["domain"] == "full_window", "invalid time scope")
        logical = compact([row[k] for k in ("scenario", "primary", "secondary", "ordinal", "visit", "quantity")])
        keys = [config, logical, row["method"], row["revision"], row["kind"], pair]
        if "key_revision" in model:
            require(model["key_revision"] == "conjkit-row-v2", "unknown storage key revision")
            scope = None
            if visit is not None:
                observed = geometry[pair]["visits"][visit]
                scope = [observed[k] for k in ("begin_ns", "end_ns", "confirmed", "inside_lo_ns",
                         "inside_hi_ns", "minimum_lo_ns", "minimum_hi_ns")]
            require("visit_scope" in row and scope == row["visit_scope"], "substituted visit scope")
            keys.extend([row["stage"], scope])
        identity = compact(keys)
        require(digest(identity.encode()) == row["key"], "storage identity mismatch")
        found.add((pair, ordinal, visit))
        value = row["value"]
        valid = row["status"] == "computed"
        require((type(value) in (int, float) and math.isfinite(value) and value >= 0.
                 and (row["units"] == "entries" or value <= 1.)) if valid else value is None,
                "invalid value or absent status")
        evidence = ("unavailable" if not valid else "estimated_count" if row["units"] == "entries"
                    else "model_upper_bound" if row["quantity"] == "upper_bound" else "diagnostic_point")
        require(row["evidence"] == evidence, "evidence does not match quantity")
        verify_intervals(row)
        required += row["required"]
        missing += row["required"] and not valid
    expected = set()
    for pair, g in geometry.items() if geometry else [(None, None)]:
        for ordinal, request in enumerate(requests):
            local = g is not None and request["method"] in LOCAL
            for visit in range(len(g["visits"])) if local else [None]:
                expected.add((pair, ordinal, visit))
    require(found == expected and len(found) == len(rows), "incomplete visit or method inventory")
    require(required == inventory["mandatory"] and missing == coverage["incomplete"] and
            coverage["complete"] is (missing == 0), "inconsistent coverage")
    verify_policy(run)


## @brief Verify the trusted seal, each payload, the keyed scientific digest and the row inventory.
# @param source Read-only completed result directory.
# @param expected SHA-256 of checksums.json captured at publication.
# @return Saved native evidence for display only.
def load(source, expected):
    require(not source.is_symlink() and source.is_dir(), "invalid saved directory")
    require({p.name for p in source.iterdir()} == PAYLOADS | {"checksums.json"}, "unexpected saved files")
    require(all(not p.is_symlink() and p.is_file() for p in source.iterdir()), "unsafe payload")
    seal = (source/"checksums.json").read_bytes()
    require(digest(seal) == expected, "untrusted checksum manifest")
    checks = parse(seal)
    require(set(checks) == PAYLOADS, "incomplete checksum roster")
    files = {name: (source/name).read_bytes() for name in checks}
    require(all(digest(raw) == checks[name] for name, raw in files.items()), "payload checksum mismatch")
    records = {}
    rows = []
    for line in files.pop("results.jsonl").splitlines():
        row = parse(line)
        key = row["key"]
        require(re.fullmatch("[a-f0-9]{64}", key) and key not in records, "duplicate or invalid row key")
        records[key] = b'"'+key.encode()+b'":'+line
        rows.append(row)
    run = {name[:-5]: parse(raw) for name, raw in files.items()}
    run["rows"] = rows
    canonical = b"{"+b",".join(records[key] for key in sorted(records))+b"}"
    require(digest(canonical) == run["manifest"]["scientific_sha256"], "scientific digest mismatch")
    reconcile(run)
    return run


## @brief Label one row without conflating an ordinal, a visit and a full-window calculation.
# @param row Native evidence.
# @return Readable result identity.
def label(row):
    if row["kind"] == "plane":
        return f'#{row["ordinal"]}  {row["method"].removeprefix("conjkit.")}'
    scope = "window" if row["visit"] is None else "visit "+str(row["visit"]+1)
    return f'{row["scenario"]}   {row["primary"]} / {row["secondary"]}   {scope}'


## @brief Protect dynamic labels in text cells without emitting executable content.
# @param item Saved value.
# @return Escaped HTML text.
def text(item):
    return escape(str(item)) if item is not None else "Unavailable"


## @brief Build a keyboard-scrollable, captioned data table with visible column headings.
# @param title Section name.
# @param columns Ordered column labels.
# @param rows Ordered sequences of cell values.
# @return Offline HTML table.
def table(title, columns, rows):
    header = "".join('<th scope="col">'+text(h)+'</th>' for h in columns)
    body = "".join('<tr>'+"".join('<td data-label="'+text(columns[j])+'">'+text(c)+'</td>'
                                  for j,c in enumerate(r))+'</tr>' for r in rows)
    return ('<div class="scroll" role="region" aria-label="'+text(title)+'" tabindex="0">'
            '<table><caption>'+text(title)+'</caption><thead><tr>'+header+'</tr></thead><tbody>'+
            body+'</tbody></table></div>')


## @brief Draw type-specific figures with a common print scale.
# @param run Verified scientific records.
# @return A descriptive name and a publication-size page.
def figures(run):
    adapter = campaign_figure if run["coverage"]["geometry"] else plane_figure
    with view.mpl.rc_context({"font.serif": ["STIXGeneral"], "text.parse_math": False,
                              "pdf.fonttype": 42, "mathtext.fontset": "stix"}):
        yield from adapter.figures(run)


## @brief Give the reader the conclusion supported by the current data and nothing more.
# @param run Verified study.
# @return Short title, qualification and completeness label.
def finding(run):
    coverage, rows = run["coverage"], run["rows"]
    if not coverage["geometry"]:
        return ("Encounter-plane comparison",
                "The table shows each estimate at its recorded precision. "
                "Only comparable disk calculations share a numerical reference.")
    faults = [r for r in rows if r["required"] and r["status"] != "computed"]
    if faults and all(r["status"] == "missing_velocity_covariance" for r in faults):
        objects = {r[role] for r in faults for s in r.get("segments", [])
                   for role, affected in zip(("primary", "secondary"), s.get("covariance_mismatch", []))
                   if affected}
        return ("Missing velocity covariance for " + ", ".join(sorted(objects)),
                "Full-window counts require velocity covariance and position–velocity "
                "cross-covariance. Local Pc uses the position block.")
    if faults and all(r["status"] == "missing_covariance" for r in faults):
        axis = campaign_figure.scale_for(coverage["geometry"])
        pairs = {g["pair_digest"]:g["primary"]+" / "+g["secondary"] for g in coverage["geometry"]}
        affected = {pairs[r["pair_digest"]] for r in faults if r["pair_digest"] in pairs}
        gaps = {(s["begin_ns"], s["end_ns"]) for r in faults
                for s in r.get("segments", []) if s["count"] is None}
        if len(affected) == len(gaps) == 1:
            a,b = next(iter(gaps))
            interval = campaign_figure.elapsed(a,axis)+"–"+campaign_figure.elapsed(b,axis)
            return ("Missing covariance for "+next(iter(affected)),
                    f"The {interval} {axis[1]} interval lacks covariance. Nominal visits remain visible. "
                    "Recover the missing data before comparing full-window counts.")
        return ("Missing covariance blocks the comparison",
                "Recover the missing uncertainty data and repeat the affected intervals. "
                "Nominal visits remain visible where geometry is available.")
    if not coverage["complete"]:
        return ("The comparison is incomplete",
                "Check each unresolved visit, parent match and calculation before comparing trajectories.")
    actual = {s["id"] for s in run["manifest"]["resolved"]["scenarios"] if s["role"] == "reconstruction"}
    if actual:
        summary = []
        for g in coverage["geometry"]:
            if g["scenario"] not in actual:
                continue
            for key, kind in (("introduced", "new"), ("removed", "removed")):
                n = g[key]
                if n:
                    pair = g["primary"]+" / "+g["secondary"]
                    summary.append(f"{n} {kind} visit{'s' if n != 1 else ''} for {pair} "
                                   f"relative to {g['parent']}")
        return ("Reconstructed trajectory compared with the plan",
                ". ".join(summary or ["No change in visit counts across the recorded pairs"])+
                ". The supplied arc already includes the recorded command.")
    changes = [g for g in coverage["geometry"] if g["introduced"]]
    if len(changes) == 1:
        g = changes[0]
        pair = g["primary"]+" / "+g["secondary"]
        return (("New visit for " if g["introduced"] == 1 else "New visits for ")+pair,
                f"Compare {g['scenario']} with {g['parent']} across every affected pair. "
                "Verifying execution requires a separate measurement.")
    if changes:
        return ("New visits on multiple pairs",
                "Review each affected pair against the parent trajectory before assessing an alternative.")
    return ("Supplied trajectory comparison",
            "The study covers only the recorded objects, trajectories and time window.")


## @brief Summarize coverage before exposing the full lists of identifiers and hashes.
# @param run Verified campaign.
# @return Self-contained HTML with no scripting dependency.
def overview(run):
    model = run["manifest"]["resolved"]
    coverage = run["coverage"]
    groups, records = campaign_figure.paired(run)
    axis = campaign_figure.scale_for(coverage["geometry"])
    unit = axis[1]

    ## @brief Display relative times from the same integer origin as the plot.
    # @param ns Absolute TAI time.
    # @return Exact text offset.
    def offset(ns):
        return campaign_figure.elapsed(ns, axis)

    end = max(int(g["end_ns"]) for g in coverage["geometry"])
    fields = [("Window start", campaign_figure.clock(axis[0], model)),
              ("Duration", offset(end)+" "+unit),
              ("Screening radius", f"{model['screen_m']} m"),
              ("Combined radius", f"{model['radius_m']} m"),
              ("Frame", model["frame"])]
    header = '<dl class="facts">' + ''.join('<div><dt>'+text(k)+'</dt><dd>'+text(v)+'</dd></div>'
                                          for k,v in fields)+'</dl>'
    items = []
    for group in groups:
        for g in group:
            pair = g["primary"]+" / "+g["secondary"]
            times = [offset(v["minimum_lo_ns"])+"–"+offset(v["minimum_hi_ns"])
                     if v["minimum_lo_ns"] is not None else "Unresolved" for v in g["visits"]]
            bounds = ", ".join(times) if times else "None" if g["status"] == "computed" else "Unresolved"
            entries = [r for r in records[g["pair_digest"]] if r["quantity"] == "expected_inward_entries"]
            for row in entries:
                gaps = [offset(s["begin_ns"])+"–"+offset(s["end_ns"])+" "+unit
                        for s in row.get("segments",[]) if s["count"] is None]
                gaps.extend("Transition at "+offset(ns)+" "+unit
                            for ns in campaign_figure.failed_transitions(row))
                status = row["status"].replace("_"," ").capitalize()
                if gaps:
                    status += " · "+", ".join(gaps)
                label = g["scenario"] + (" #"+str(row["ordinal"]) if len(entries)>1 else "")
                items.append((pair, label, campaign_figure.change(g), bounds,
                              campaign_figure.estimate(row["value"]),status))
    return header+table("Comparison by object pair", ["Pair", "Trajectory", "Visit change",
                        f"Closest approach from start ({unit})", "Expected entries", "Count status"], items)


## @brief First screen of the script-free report with a direct comparison and drill-down records.
# @param run Verified study.
# @param images Pairs of figure names and encoded PNGs.
# @return Opening HTML and summary content.
def brief(run, images):
    c = run["coverage"]
    title, qualification = finding(run)
    campaign = bool(c["geometry"])
    status = "Complete" if c["complete"] else "Incomplete"
    family = "Supplied trajectories" if campaign else "Fixed plane"
    style = Path(__file__).with_name("study.css").read_text(encoding="utf-8")
    parts = ['''<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src data:; style-src 'unsafe-inline'">
<title>Conjkit · ''', text(title), '</title><style>',style,'</style></head><body>',
             '<header><nav><b>CONJKIT</b><span>'+family+'</span><a href="#evidence">Inspect evidence ↓</a></nav></header>',
             '<main><div class="summary"><div class="state '+('ok' if c["complete"] else 'hold')+'">'+status+
             ' coverage</div><span>'+str(c["attempts"])+' recorded attempts &nbsp; / &nbsp; '+
             str(c["incomplete"])+' unresolved obligations</span></div>',
             '<h1>'+text(title)+'</h1><p class="lead">'+text(qualification)+'</p>',
             '<aside><b>No maneuver authorization</b> · Research estimates only. '+
             ('Expected inward entries count repeated passages. Local plane probabilities apply to individual visits.'
              if campaign else 'A point estimate cannot establish operational clearance.')+'</aside>']
    if campaign:
        parts.append(overview(run))
    for i,(name, data) in enumerate(images,1):
        parts.append('<figure><img src="data:image/png;base64,'+data+'" alt="'+text(name)+
                     '. Full values follow in the evidence tables."><figcaption>Fig. '+str(i)+
                     ' &nbsp; '+text(name)+'</figcaption></figure>')
    parts.append('<h2 id="evidence">Evidence and provenance</h2>'
                 '<p>Expand each section for full precision, input lineage and diagnostic results.</p>')
    return ''.join(parts)


## @brief Assemble accessible full-precision evidence alongside the SciencePlots figures.
# @param run Verified native study.
# @param images Figure labels and inline images.
# @return Standalone HTML without scripts or network dependencies.
def page(run, images):
    manifest, coverage, assessment = (run[k] for k in ("manifest", "coverage", "assessment"))
    model = manifest["resolved"]
    pieces = [brief(run, images), '<details><summary>Source records and times</summary>',
              '<p>Scientific SHA-256 <code>'+text(manifest["scientific_sha256"])+'</code></p>']
    geometry = coverage["geometry"]
    if geometry:
        pieces.append('<h2>Supplied trajectories</h2><p>All times are integer TAI nanoseconds. '
                      'Receipt cutoff '+text(model["cutoff_ns"])+'. Dependence '+text(model["dependence"])+
                      '. Frame '+text(model["frame"])+'. Combined radius '+text(model["radius_m"])+' m.</p>')
        pieces.append(table("Scenario roles", ["Scenario", "Role", "Parent"],
                            [(s["id"], s["role"], s["parent"] or "None") for s in model["scenarios"]]))
        measured = [(s["id"], s["parent"], s["execution"]) for s in model["scenarios"] if "execution" in s]
        if measured:
            pieces.append(table("Command and measurement records", ["Scenario", "Plan", "Object ID",
                                "Command ID", "Execution (TAI ns)", "Measurement SHA-256"],
                                [(name, parent, e["object_id"], e["command_id"], e["epoch_ns"],
                                  e["measurement"]) for name, parent, e in measured]))
            pieces.append('<p>Execution is attributed to the supplied archive. '
                          'This report checks the links and timing of those records.</p>')
        if model.get("workflow") == "historical_replay":
            pieces.append('<p>Historical replay uses the original receipt cutoff.</p>')
        pieces.append('<p>Only supplied roles are represented. A candidate trajectory is not evidence of execution.</p>')
        pieces.append(table("Input revisions", ["Scenario", "Object", "Revision", "Conditioning",
                             "Created", "Received", "Expires"], [(p["scenario"], p["name"], p["revision"],
                             p["conditioning"], p["created_ns"], p["received_ns"], p["expires_ns"])
                             for p in model["products"]]))
        if "key_revision" in model:
            pieces.append(table("Residual uncertainty and trajectory support",
                ["Scenario", "Object", "In covariance", "Explicit perturbations", "Position error (m)",
                 "Derivative error (m per normalized interval)"],
                [(p["scenario"], p["name"], ", ".join(p["marginalized"]) or "None declared",
                  ", ".join(p["perturbed"]) or "None declared", p["position_error_m"],
                  p["derivative_error_m"]) for p in model["products"]]))
        pieces.append(table("Archive input validity", ["Path", "Role", "Created", "Received", "Expires"],
                            [(c["path"], c["kind"], c["created_ns"], c["received_ns"], c["expires_ns"])
                             for c in model["archive_clocks"]]))
        pieces.append(table("Pair coverage", ["Scenario", "Pair", "Begin", "End", "Status", "Visits",
                             "Changes from parent"], [(g["scenario"], g["primary"]+" / "+g["secondary"],
                             g["begin_ns"], g["end_ns"], g["status"], len(g["visits"]),
                             f'{g["introduced"]} introduced, {g["removed"]} removed' if g["associated"]
                             else "Unassociated" if g["parent"] else "Baseline") for g in geometry]))
        visits = [(g["scenario"], g["primary"]+" / "+g["secondary"], i, v["confirmed"], v["begin_ns"],
                   v["end_ns"], v["minimum_lo_ns"], v["minimum_hi_ns"]) for g in geometry
                  for i, v in enumerate(g["visits"], 1)]
        if visits:
            pieces.append(table("Visit intervals and minimum brackets", ["Scenario", "Pair", "Visit",
                                "Confirmed", "Begin", "End", "Earliest minimum", "Latest minimum"], visits))
    pieces.append("</details><details><summary>Method results and interval support</summary>")
    groups = defaultdict(list)
    for row in run["rows"]:
        groups[row["scenario"], row["method"], row["ordinal"], row["quantity"], row["domain"], row["units"]].append(row)
    peaks = []
    for (_, method, ordinal, quantity, domain, units), records in groups.items():
        available = [r for r in records if r["value"] is not None]
        largest = max((r["value"] for r in available), default=None)
        if available:
            names = ", ".join(label(r) for r in available if r["value"] == largest)
        else:
            names = "Unavailable"
        peaks.append((names, f"#{ordinal} {method}", quantity, domain, largest, units,
                      f"{len(available)} of {len(records)}"))
    pieces.append(table("Largest available individual estimates within each scope",
                        ["Result", "Request", "Quantity", "Domain", "Value", "Units", "Available"], peaks))
    pieces.append(table("Recorded evidence", ["Result", "Method", "Required", "Status", "Evidence",
                        "Value", "Units", "Reported limits", "Missing intervals", "Key"],
                        [(label(r), r["method"], r["required"], r["status"], r["evidence"], r["value"],
                          r["units"], r.get("limits", "None supplied"), r["missing"], r["key"]) for r in run["rows"]]))
    segments = [(label(r), s["begin_ns"], s["end_ns"], s["status_code"], s["count"], s.get("refinement_delta"))
                for r in run["rows"] for s in r.get("segments", [])]
    if segments:
        pieces.append(table("Interval support and numerical refinement", ["Result", "Begin", "End",
                            "Status code", "Entries", "Refinement change"], segments))
    transitions = [(label(r), j["object"], j["epoch_ns"], j["status_code"])
                   for r in run["rows"] for j in r.get("transitions", [])]
    if transitions:
        pieces.append(table("Transition evidence", ["Result", "Object", "Epoch (TAI ns)", "Status code"],
                            transitions))
    pieces.append("</details><details><summary>Assessment and policy comparisons</summary><p>"+text(assessment["status"])+
                  (" · "+text(assessment["as_of_ns"])+" TAI ns" if assessment["as_of_ns"] is not None else "")+"</p>")
    if assessment.get("comparisons"):
        names = {r["key"]: label(r) for r in run["rows"]}
        pieces.append("<p>Assessment policy SHA-256 <code>"+text(assessment["policy_sha256"])+"</code></p>")
        pieces.append(table("Native policy comparisons", ["Result", "Cut", "Point at or above",
                            "Planning", "Post", "Review", "Disagreement", "Reason"],
                            [(names[c["key"]], c["cut"], c["point_at_or_above"], c["planning"], c["post"],
                              c["review"], c["disagreement"], c["reason"]) for c in assessment["comparisons"]]))
    pieces.append('</details></main></body></html>')
    return "".join(pieces)


## @brief Publish an offline HTML and PDF report after all files and figures pass preflight.
# @param source Existing v1 run.
# @param destination Fresh output directory outside the input run.
# @param expected Trusted lowercase SHA-256 of checksums.json.
def render(source, destination, expected):
    require(not destination.exists() and not destination.is_symlink() and
            source.resolve() not in destination.resolve().parents, "choose a new output outside the run")
    run = load(source, expected)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with view.mpl.rc_context(), tempfile.TemporaryDirectory(dir=destination.parent) as parent:
        view.style()
        view.mpl.rcParams["text.parse_math"] = False
        stage = Path(parent)/"figures"
        stage.mkdir(mode=0o700)
        images, captions = [], []
        with PdfPages(stage/"study.pdf", metadata={"Author": "Watson", "Title": "Conjkit study"}) as pdf:
            for title, fig in figures(run):
                try:
                    view.preflight(fig)
                    pdf.savefig(fig)
                    number = len(images)+1
                    fig.savefig(stage/f"figure-{number:02}.png", dpi=600, facecolor="white",
                                metadata={"Author":"Watson", "Title":title})
                    captions.append(f"Fig. {number}. {title}.")
                    buffer = io.BytesIO()
                    fig.savefig(buffer, format="png", dpi=180)
                    images.append((title, base64.b64encode(buffer.getvalue()).decode("ascii")))
                finally:
                    view.plt.close(fig)
        if run["coverage"]["geometry"]:
            captions.append("Bars show nominal visits. Ticks mark the bounds on closest approach. "
                            "Times are relative to the labeled epoch. Expected inward entries include repeated "
                            "crossings. Local plane estimates apply to individual visits, which may be dependent. "
                            "An incomplete window has no total. A small positive count may be too small to see "
                            "on the bar chart. Check the table for the recorded value.")
        else:
            captions.append("Covariance contours and the combined hard-body radius use the same spatial "
                            "scale. Step differences compare recorded binary64 values for compatible disk "
                            "requests. Agreement between methods alone cannot establish absolute accuracy.")
        (stage/"captions.txt").write_text("\n\n".join(captions)+"\n", encoding="utf-8")
        (stage/"study.html").write_text(page(run, images), encoding="utf-8")
        stage.rename(destination)


## @brief Render an authenticated saved record without reading trajectory sources or invoking a solver.
# @return Zero on publication. Invalid or untrusted input returns a nonzero status.
def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("run", type=Path, help="Saved conjkit.run/v1 directory")
    parser.add_argument("--out", type=Path, required=True, help="New figure directory outside the input")
    parser.add_argument("--sha256", required=True, help="Trusted SHA-256 of the original checksums.json")
    args = parser.parse_args()
    try:
        render(args.run, args.out, args.sha256)
    except (ValueError, OSError, KeyError, TypeError, OverflowError, IndexError, AttributeError) as error:
        print(error, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
