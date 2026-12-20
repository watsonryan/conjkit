## @file maneuver.py
# @brief Link a pinned CDM and explicit catalog to a native transverse impulse and screening study.
# @author Watson
"""Compare signed transverse impulses against coast on an explicit short encounter window.

The screening model uses two-body dynamics, GCRF states at the same CDM TCA,
independent position errors and frozen RTN covariance entries. It excludes
execution dispersion, velocity uncertainty and any encounters outside the
declared local window or catalog. A threshold crossing is a review signal.
"""
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess

from history import require, unique
from view import fields


## @brief Read a finite binary64 quantity, excluding JSON truth values.
# @param x Numeric JSON token.
# @return Validated quantity.
def number(x):
    if type(x) not in (float, int) or not math.isfinite(x):
        raise ValueError("Expected a finite number")
    return float(x)


## @brief Validate a numerical array.
# @param values Numeric list.
# @param size Required length, or None for a variable nonempty grid.
# @return Validated values.
def vector(values, size=None):
    if not isinstance(values, list) or not values or (size and len(values) != size):
        raise ValueError("Missing or incomplete maneuver input")
    return list(map(number, values))


## @brief Require declared validity across the entire requested interval.
# @param coverage Declared start and end offsets from CDM TCA.
# @param begin First second needed.
# @param end Last second needed.
def covers(coverage, begin, end):
    start, stop = vector(coverage, 2)
    if start > begin or stop < end:
        raise ValueError("Insufficient declared trajectory coverage")


## @brief Check identity and scope before passing the exact CDM bytes to the native calculator.
# @param path Plan location for resolving the CDM.
# @param data Decoded plan.
# @return Pinned CDM bytes and ordered secondary names.
def sources(path, data):
    require(data, "synthetic event_id cdm sha256 message_id epoch_utc tai_minus_utc frame model "
            "primary target radius_m cut window_s coast_coverage_s leads_s dv_mps required catalog",
            ("@file", "@brief", "@author"))
    for key in ("@file", "@brief", "@author"):
        data.pop(key, None)
    if not isinstance(data["catalog"], list):
        raise ValueError("Expected a list of additional secondaries")
    for obj in data["catalog"]:
        require(obj, "object coverage_s state cov_rtn_m2 radius_m")
    if (type(data["synthetic"]) is not bool or data["frame"] != "GCRF"
            or data["model"] != "independent-frozen-RTN" or not 0 < number(data["cut"]) <= 1
            or type(data["tai_minus_utc"]) is not int or not 10 <= data["tai_minus_utc"] <= 99):
        raise ValueError("Invalid study label, model, cut or UTC offset")
    if not isinstance(data["cdm"], str) or Path(data["cdm"]).is_absolute():
        raise ValueError("Expected relative CDM path")
    product = (path.parent / data["cdm"]).resolve()
    if path.parent not in product.parents:
        raise ValueError("CDM must be under the plan directory")
    raw = product.read_bytes()
    header, objects = fields(raw)
    if (hashlib.sha256(raw).hexdigest() != data["sha256"]
            or header["MESSAGE_ID"] != data["message_id"]
            or header["TCA"].removesuffix("Z") + "Z" != data["epoch_utc"]
            or [obj["OBJECT_NAME"] for obj in objects] != [data["primary"], data["target"]]):
        raise ValueError("Maneuver plan does not match the CDM")
    names = [data["target"]] + [obj["object"] for obj in data["catalog"]]
    labels = [data["primary"], *names]
    if (any(not isinstance(k, str) or not k or not k.isprintable() or k.strip() != k
            for k in [data["event_id"], *labels]) or names != data["required"]
            or len({" ".join(k.split()) for k in labels}) != len(labels)):
        raise ValueError("Incomplete or ambiguous secondary inventory")
    return raw, names


## @brief Validate all rows before constructing the request for the trusted calculator.
# @param data Decoded maneuver plan.
# @param raw Pinned CDM.
# @return Native input bytes, grid with coast first and pair radii in catalog order.
def request(data, raw):
    lo, hi = vector(data["window_s"], 2)
    leads, impulses = vector(data["leads_s"]), vector(data["dv_mps"])
    if (not lo < 0 < hi or min(leads) <= -lo or 0. in impulses
            or any(sorted(set(axis)) != axis for axis in (leads, impulses))
            or len(leads)*len(impulses)*(1+len(data["catalog"])) > 100000):
        raise ValueError("Invalid window, burn grid or work limit")
    covers(data["coast_coverage_s"], -max(leads), hi)
    grid = list(itertools.product(leads, impulses))
    radii = [number(data["radius_m"])]
    lines = [[data["tai_minus_utc"], lo, hi, radii[0], len(data["catalog"]), len(grid)]]
    for obj in data["catalog"]:
        covers(obj["coverage_s"], lo, hi)
        matrix = obj["cov_rtn_m2"]
        if not isinstance(matrix, list) or len(matrix) != 3:
            raise ValueError("Expected full RTN position covariance")
        covariance = [x for row in matrix for x in vector(row, 3)]
        radii.append(number(obj["radius_m"]))
        lines.append([*vector(obj["state"], 6), *covariance, radii[-1]])
    if min(radii) <= 0:
        raise ValueError("Expected positive combined radii")
    controls = "".join(" ".join(map(str, line)) + "\n" for line in lines + grid)
    return controls.encode("ascii") + raw, [(0., 0.)] + grid, radii


## @brief Run and check a complete Cartesian grid with every required secondary.
# @param plan_path UTF-8 JSON plan naming the pinned CDM and local secondary inventory.
# @param driver Trusted native maneuver executable.
# @param visible Optional event-to-digest mapping of latest receipts at the study cutoff.
# @return Original study parameters, plan digest, coast and all signed transverse burn results.
def load(plan_path, driver, visible=None):
    path = Path(plan_path).resolve()
    encoded = path.read_bytes()
    try:
        data = json.loads(encoded, object_pairs_hook=unique)
        if visible is not None and (data["event_id"] not in visible
                                    or data["sha256"] != visible[data["event_id"]]):
            raise ValueError("plan must use the latest visible CDM")
        raw, names = sources(path, data)
        payload, grid, radii = request(data, raw)
    except (KeyError, TypeError, OverflowError) as exc:
        raise ValueError("Missing or invalid maneuver input") from exc
    run = subprocess.run([str(Path(driver).resolve())], input=payload, capture_output=True)
    if run.returncode:
        raise ValueError(run.stderr.decode(errors="replace").strip() or "Maneuver study failed")
    records = run.stdout.splitlines()
    if len(records) != len(names) * len(grid):
        raise ValueError("Incomplete native maneuver grid")
    rows = []
    lo, hi = data["window_s"]
    for k, (lead, dv) in enumerate(grid):
        screens = []
        for i, name in enumerate(names):
            row = records[k * len(names) + i]
            a, b, index, tca, miss, speed, pc = vector(list(map(float, row.split())), 7)
            if ((a, b, index) != (lead, dv, i) or not lo < tca < hi or miss < 0.
                    or speed < 1000. or not 0. < pc <= 1.):
                raise ValueError("Inconsistent native maneuver row")
            above = pc >= data["cut"]
            introduced = above and k > 0 and not rows[0]["screens"][i]["above"]
            screens.append(dict(object=name, tca_s=tca, miss_m=miss, speed_mps=speed, pc=pc,
                                radius_m=radii[i], above=above, introduced=introduced))
        rows.append(dict(lead_s=lead or None, dv_mps=dv, screens=screens,
                         new=[s["object"] for s in screens if s["introduced"]],
                         worst_pc=max(s["pc"] for s in screens), target_pc=screens[0]["pc"]))
    return dict(data, plan_sha256=hashlib.sha256(encoded).hexdigest(), coast=rows[0], candidates=rows[1:])


## @brief Verify that every saved trial has exactly one screen per declared secondary.
# @param plan Saved native plan with coast, complete trial grid and comparison summaries.
def verify_saved(plan):
    names = [plan["target"]] + [obj["object"] for obj in plan["catalog"]]
    _, grid, radii = request(plan, b"")
    rows = [plan["coast"]] + plan["candidates"]
    if (len(rows) != len(grid) or names != plan["required"]
            or len(set(names + [plan["primary"]])) != len(names) + 1):
        raise ValueError("incomplete trial roster")
    lo, hi = plan["window_s"]
    for k, ((lead, dv), row) in enumerate(zip(grid, rows)):
        screens = row["screens"]
        if ((row["lead_s"], row["dv_mps"]) != (lead or None, dv)
                or [s["object"] for s in screens] != names):
            raise ValueError("trial or pair roster mismatch")
        introduced = []
        for i, s in enumerate(screens):
            above = number(s["pc"]) >= plan["cut"]
            new = above and k > 0 and not rows[0]["screens"][i]["above"]
            if (not 0. < s["pc"] <= 1. or not lo < number(s["tca_s"]) < hi
                    or number(s["miss_m"]) < 0. or number(s["speed_mps"]) < 1000.
                    or s["radius_m"] != radii[i] or s["above"] != above or s["introduced"] != new):
                raise ValueError("inconsistent saved screen")
            if new:
                introduced.append(s["object"])
        if (row["new"] != introduced or row["worst_pc"] != max(s["pc"] for s in screens)
                or row["target_pc"] != screens[0]["pc"]):
            raise ValueError("inconsistent trial summary")
