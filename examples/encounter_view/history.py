## @file history.py
# @brief Replay explicitly associated CDMs and schedule a point-estimate review queue.
# @author Watson
"""Study-only CDM revisions with one caller-supplied UTC offset across the archive.

The manifest fixes membership, revision numbers, receipt times, policy and last
burn opportunities. Each visible message gets its own native calculation. All
hours in the output are relative to the receipt cutoff. Any changed mission
constraints require a new manifest valid for the requested cutoff.
"""
from datetime import datetime, timedelta
import hashlib
import json
import math
from pathlib import Path
import re
import sys

import numpy as np

import view


## @brief Ordered serial margins in assessment::Margins.
STAGES = ("propagation", "trade", "screening", "coordination", "uplink", "execution")
## @brief Scale for exact UTC arithmetic with no offset change.
NS = 1_000_000_000
## @brief Number of nanoseconds per nominal hour.
HOUR = 3600 * NS
## @brief Epoch for integer time coordinates within one constant UTC offset.
EPOCH = datetime(1970, 1, 1)
## @brief Representative order of human attention in this example.
QUEUE = ("Overdue", "Escalate", "Review", "Past")


## @brief Parse a UTC calendar or ordinal label without binary floating-point rounding.
# @param label UTC label with mandatory Z, through nine fractional digits.
# @return Nanoseconds since 1970-01-01 UTC, counting 86400 seconds per day.
def utc_ns(label):
    match = isinstance(label, str) and re.fullmatch(
        r"([0-9]{4})-([0-9]{2}-[0-9]{2}|[0-9]{3})T([0-9]{2}:[0-9]{2}:[0-9]{2})"
        r"(?:\.([0-9]{1,9}))?Z", label)
    if not match:
        raise ValueError("expected UTC timestamp with Z")
    year, day, time, fraction = match.groups()
    fmt = "%Y-%jT%H:%M:%S" if len(day) == 3 else "%Y-%m-%dT%H:%M:%S"
    stamp = datetime.strptime(f"{year}-{day}T{time}", fmt)
    if stamp.year != int(year) or not 1972 <= stamp.year <= 2261:
        raise ValueError("unsupported UTC date")
    delta = stamp - EPOCH
    return (delta.days * 86400 + delta.seconds) * NS + int((fraction or "").ljust(9, "0"))


## @brief Format an exact integral time for operator display and export.
# @param ns Nanoseconds from utc_ns or a schedule in the same constant-offset interval.
# @return Calendar UTC label ending in Z.
def utc_text(ns):
    seconds, fraction = divmod(ns, NS)
    stamp = EPOCH + timedelta(seconds=seconds)
    if not 1972 <= stamp.year <= 2261:
        raise ValueError("unsupported UTC date")
    suffix = f".{fraction:09d}".rstrip("0") if fraction else ""
    return stamp.isoformat() + suffix + "Z"


## @brief Reject ambiguous keys in a JSON object.
# @param entries Parsed pairs in source order.
# @return Dictionary with one value per key.
def unique(entries):
    record = dict(entries)
    if len(record) != len(entries):
        raise ValueError("duplicate manifest key")
    return record


## @brief Check an exact manifest schema so unsupported policy changes cannot go unnoticed.
# @param record Parsed JSON object.
# @param keys Space-separated required field names.
# @param optional Optional fields.
def require(record, keys, optional=()):
    required = set(keys.split())
    if not isinstance(record, dict) or required - record.keys() or record.keys() - required - set(optional):
        raise ValueError(f"expected manifest fields {keys}")


## @brief Check integer parameters without accepting booleans as numbers.
# @param value Manifest scalar.
# @param low Inclusive lower bound.
# @param high Inclusive upper bound.
# @return Validated integer.
def integer(value, low=0, high=2**31-1):
    if type(value) is not int or not low <= value <= high:
        raise ValueError(f"expected integer in [{low}, {high}]")
    return value


## @brief Validate a positive policy parameter.
# @param value JSON number.
# @return Positive finite value for the calculator.
def positive(value):
    if type(value) not in (float, int) or not 0 < value <= sys.float_info.max:
        raise ValueError("expected positive finite number")
    return float(value)


## @brief Reject a malformed covariance in legacy records without inferring new measurements.
# @param cov Symmetric projected covariance in square meters.
def check_legacy_covariance(cov):
    matrix = np.asarray(cov, dtype=float)
    if (matrix.shape != (2, 2) or not np.isfinite(matrix).all() or
            not np.array_equal(matrix, matrix.T)):
        raise ValueError("invalid plane covariance")
    try:
        np.linalg.cholesky(matrix)
    except np.linalg.LinAlgError as error:
        raise ValueError("invalid plane covariance") from error


## @brief Evaluate an individual visible update using the original bytes and native selector.
# @param base Archive directory containing the manifest.
# @param row Explicit revision, receipt and relative file path.
# @param settings Study inputs shared across all events.
# @param radius Optional event-specific combined radius override.
# @param driver Trusted local encounter_view executable.
# @param now Receipt cutoff in nanoseconds.
# @param motion Optional output mapping from visible CDM digest to its offline orbit page.
# @param rate_samples Optional separate native integration budget per visible record.
# @return Evidence with numerical summaries and original source identity.
def revision(base, row, settings, radius, driver, now, motion, rate_samples=None):
    require(row, "revision received file", ("sha256",))
    path = row["file"]
    if not isinstance(path, str) or Path(path).is_absolute() or not path:
        raise ValueError("expected relative CDM path")
    source = (base / path).resolve()
    if base not in source.parents:
        raise ValueError("CDM outside the manifest directory")
    raw = source.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if "sha256" in row and row["sha256"] != digest:
        raise ValueError(f"CDM digest mismatch for {path}")
    native = view.snapshot(raw, driver, settings["tai_minus_utc"], settings["shared"], radius,
                           rate_samples=rate_samples, allow_unavailable=True)
    header, objects = view.fields(raw)
    created = utc_ns(header["CREATION_DATE"].removesuffix("Z") + "Z")
    tca = utc_ns(header["TCA"].removesuffix("Z") + "Z")
    received = utc_ns(row["received"])
    if created > received:
        raise ValueError("creation after receipt")
    status = native.get("status", "present" if native["pc"] is not None else "unavailable")
    has_plane = native.get("cov_m2") is not None
    if has_plane and "status" not in native:
        check_legacy_covariance(native["cov_m2"])
    major, minor, area = (native.get(k) for k in ("sigma_major_m", "sigma_minor_m", "area95_m2"))
    view.provider_pc(header)  # Validate the exact token before retaining its original text.
    if motion is not None and has_plane:
        event = dict(header=header, objects=objects, cut=settings["cut"], selected=native, alternative=None)
        motion[digest] = view.orbit_page([event])
    return dict(revision=integer(row["revision"], 1), sha256=digest, source=raw.decode("utf-8"),
                status=status, reason=native.get("reason"), selected_record=native.get("selected_record"),
                selected_sha256=native.get("selected_sha256"), diagnostic=native.get("diagnostic"),
                message_id=header["MESSAGE_ID"], originator=header["ORIGINATOR"],
                objects=[dict(catalog=o["CATALOG_NAME"], designator=o["OBJECT_DESIGNATOR"],
                              name=o["OBJECT_NAME"]) for o in objects],
                created=utc_text(created), received=utc_text(received),
                received_h=(received - now) / HOUR, tca=utc_text(tca),
                provider_pc=header.get("COLLISION_PROBABILITY"),
                provider_method=header.get("COLLISION_PROBABILITY_METHOD"),
                pc=native["pc"], method=view.METHOD.get(native.get("method"), "Unavailable"),
                method_code=native.get("method"), issues=view.issues(native),
                review=status != "present" or view.needs_review(native),
                stage_reasons=native.get("reasons", []),
                miss_m=native.get("miss_m"), radius_m=native["radius_m"],
                cov_m2=native.get("cov_m2"), sigma_major_m=major, sigma_minor_m=minor, area95_m2=area)


## @brief Prioritize one latest estimate using a supplied burn time and explicit serial margins.
# @param event Manifest entry.
# @param rows Visible revisions sorted by receipt then revision.
# @param settings Policy shared by the review queue.
# @param now Inclusive receipt cutoff in nanoseconds.
# @return Review timing, priority, reasons, current result and revision evidence.
def schedule(event, rows, settings, now):
    latest = max(rows, key=lambda row: row["revision"])
    burn = utc_ns(event["latest_burn"])
    tca = utc_ns(latest["tca"])
    if burn >= tca:
        raise ValueError("latest burn must precede closest approach")
    budget = settings["margins_s"]
    deadline = burn - sum(budget.values()) * NS
    start, timeline = deadline, []
    for stage in STAGES:
        end = start + budget[stage] * NS
        timeline.append(dict(stage=stage.capitalize(), start_h=(start-now)/HOUR, end_h=(end-now)/HOUR))
        start = end
    created = utc_ns(latest["created"])
    expiry = created + settings["max_age_s"] * NS
    stale = now >= expiry
    reasons = []
    if now >= tca:
        reasons.append("Reported TCA reached")
    elif now >= deadline:
        reasons.append("Review deadline reached")
        if now >= burn:
            reasons.append("Burn window closed")
    if stale:
        reasons.append("Message age limit reached")
    if latest["pc"] is None:
        reasons.append("Pc unavailable" + (" · " + latest["reason"] if latest.get("reason") else ""))
    elif latest["pc"] >= settings["cut"]:
        reasons.append("Pc at or above cut")
    if latest["review"]:
        detail = ", ".join(latest.get("issues", []))
        reasons.append("Model review required" + (" · " + detail if detail else ""))
    if now >= tca:
        priority = "Past"
    elif now >= deadline:
        priority = "Overdue"
    else:
        priority = "Escalate" if reasons else "Review"
    names = [o["name"] for o in latest["objects"]]
    if names[0] == names[1]:
        names = [f"{o['name']} [{o['catalog']}/{o['designator']}]" for o in latest["objects"]]
    return dict(id=event["id"], primary=names[0], secondary=names[1], priority=priority,
                reasons=reasons or ["Point estimate below cut"], stale=stale,
                expires=utc_text(expiry), age_ns=str(now-created), current=not stale,
                refresh_by_review=now < expiry <= deadline, refresh_by_burn=now < expiry <= burn,
                review_by=utc_text(deadline), review_h=(deadline-now)/HOUR,
                latest_burn=utc_text(burn), burn_h=(burn-now)/HOUR,
                tca_h=(tca-now)/HOUR, timeline=timeline, latest=latest, revisions=rows)


## @brief Replay one explicitly assigned event and check visibility before reading any CDM.
# @param base Manifest directory.
# @param event Archive inputs for one ordered pair and one encounter.
# @param settings Queue policy.
# @param driver Trusted native calculator.
# @param now Inclusive receipt cutoff in nanoseconds.
# @param seen Message digests already included in the queue.
# @param motion Optional collection for receipt-specific orbit pages.
# @param rate_samples Optional separate native integration budget per visible record.
# @return Reviewed event or None when all receipts are in the future.
def replay(base, event, settings, driver, now, seen, motion, rate_samples=None):
    if not isinstance(event, dict) or not isinstance(event.get("revisions"), list) or not event["revisions"]:
        raise ValueError("expected nonempty revisions list")
    visible = []
    for receipt in event["revisions"]:
        if not isinstance(receipt, dict):
            raise ValueError("expected a CDM receipt")
        if utc_ns(receipt.get("received")) <= now:
            visible.append(receipt)
    if not visible:
        return None
    require(event, "id latest_burn revisions", ("radius_m",))
    key = event["id"]
    if not isinstance(key, str) or not key or key.strip() != key or not key.isprintable():
        raise ValueError("invalid event ID")
    radius = positive(event["radius_m"]) if "radius_m" in event else None
    rows = [revision(base, entry, settings, radius, driver, now, motion, rate_samples) for entry in visible]
    rows.sort(key=lambda r: (utc_ns(r["received"]), r["revision"]))
    numbers, identities, times = set(), set(), []
    highest = 0
    for row in rows:
        if row["sha256"] in seen or row["revision"] in numbers:
            raise ValueError("duplicate visible CDM or revision number")
        seen.add(row["sha256"])
        numbers.add(row["revision"])
        identities.add((row["originator"], tuple((o["catalog"], o["designator"]) for o in row["objects"])))
        times.append(utc_ns(row["tca"]))
        row["late"] = row["revision"] < highest
        highest = max(highest, row["revision"])
    if len(identities) != 1 or max(times) - min(times) > settings["max_tca_drift_s"] * NS:
        raise ValueError("incompatible provider, object roles or TCA span")
    return schedule(event, rows, settings, now)


## @brief Order first by urgency, then earliest deadline, descending Pc and event ID.
# @param event Scheduled event.
# @return Stable key with unavailable probabilities first at an otherwise equal priority.
def order(event):
    pc = event["latest"]["pc"]
    return (QUEUE.index(event["priority"]), utc_ns(event["review_by"]),
            -pc if pc is not None else -math.inf, event["id"])


## @brief Build a study queue using only CDMs delivered by the selected instant.
# @param manifest_path JSON archive description with complete policy.
# @param driver Trusted encounter_view executable path.
# @param as_of Optional UTC override of the archive cutoff.
# @param motion Optional output mapping for orbit pages. Only visible revisions are included.
# @param rate_samples Optional separate native integration budget per visible record.
# @return JSON-compatible queue in human review order. No point estimate authorizes action.
def load(manifest_path, driver, as_of=None, motion=None, rate_samples=None):
    path = Path(manifest_path).resolve()
    data = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique)
    require(data, "as_of synthetic shared tai_minus_utc cut margins_s max_age_s max_tca_drift_s events",
            ("@file", "@brief", "@author"))
    now = utc_ns(data["as_of"] if as_of is None else as_of)
    if type(data["shared"]) is not bool or type(data["synthetic"]) is not bool:
        raise ValueError("shared and synthetic require explicit boolean values")
    if positive(data["cut"]) > 1:
        raise ValueError("invalid probability cut")
    integer(data["tai_minus_utc"], 10, 99)
    integer(data["max_age_s"], 1)
    integer(data["max_tca_drift_s"])
    require(data["margins_s"], " ".join(STAGES))
    for seconds in data["margins_s"].values():
        integer(seconds)
    entries = data.pop("events")
    for key in ("@file", "@brief", "@author"):
        data.pop(key, None)
    if not isinstance(entries, list) or not entries:
        raise ValueError("expected a nonempty event list")
    if motion is not None:
        motion.clear()
    seen, events = set(), {}
    for entry in entries:
        event = replay(path.parent, entry, data, driver, now, seen, motion, rate_samples)
        if event:
            if event["id"] in events:
                raise ValueError("duplicate event ID")
            events[event["id"]] = event
    unresolved = sum(r["status"] != "present" for e in events.values() for r in e["revisions"])
    return dict(data, as_of=utc_text(now), events=sorted(events.values(), key=order),
                complete=bool(events) and not unresolved, unresolved=unresolved)
