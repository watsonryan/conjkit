#!/usr/bin/env python3
## @file review.py
# @brief Assemble time-bounded CDM histories for offline review.
# @author Watson
"""Review the CDM revisions delivered by the receipt cutoff."""
import argparse
import base64
import io
import hashlib
import json
from pathlib import Path
import sys
import tempfile

import view
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.transforms import Bbox


## @brief Embed an offline data set without interpreting CDM text as HTML or JavaScript.
# @param data Complete audit data including the model, CDM digests and limits.
# @param plots SciencePlots image URIs, one per event in the same order as the fleet.
# @param motion Optional mapping from CDM digests to the corresponding 3D viewers.
# @return One document with no dependency on the report directory.
def dashboard(data, plots, motion=None):
    template = Path(__file__).with_name("review.html").read_text(encoding="utf-8")
    key = "/*CONJKIT_REVIEW*/{}"
    if template.count(key) != 1:
        raise ValueError("invalid dashboard template")
    blob = json.dumps(dict(data, plots=plots, motion=motion or {}), ensure_ascii=True, allow_nan=False,
                      separators=(",", ":")).replace("<", r"\u003c")
    return template.replace(key, blob)


## @brief Reuse the two scientific histories in the browser at a scalable resolution.
# @param fig Full event sheet with the two upper plots.
# @param bounds Print crop as left, bottom, width and height in inches.
# @return Standalone vector image URI.
def image_uri(fig, bounds):
    stream = io.BytesIO()
    fig.savefig(stream, format="svg", bbox_inches=Bbox.from_bounds(*bounds), metadata={"Date": None})
    return "data:image/svg+xml;base64," + base64.b64encode(stream.getvalue()).decode("ascii")


## @brief Preflight every sheet and publish a complete report in a new private directory.
# @param data Verified fleet records and review policy.
# @param dest New directory for the HTML, audit record, PDF and print figures.
# @param motion Optional orbit viewers for each visible receipt.
# @param event_id Optional visible event to export as a separate revision figure.
def export(data, dest, motion=None, event_id=None):
    import sheets
    if dest.exists():
        raise ValueError("choose a new output directory")
    if not data["fleet"]["events"]:
        raise ValueError("no visible events to report")
    view.style()
    view.mpl.rcParams.update({"svg.fonttype": "path"})
    metadata = dict(Title="Conjkit ground review", Author="Watson", Creator="Conjkit / SciencePlots")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as temp:
        stage = Path(temp) / "report"
        stage.mkdir(mode=0o700)
        (stage / "review.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n",
                                          encoding="utf-8")
        plots = []
        with PdfPages(stage / "review.pdf", metadata=metadata) as pdf:
            for name, fig, crop in sheets.pages(data):
                try:
                    view.preflight(fig)
                    if crop:
                        plots.append(image_uri(fig, crop))
                    pdf.savefig(fig)
                    fig.savefig(stage / (name + ".png"), dpi=300, metadata=metadata)
                finally:
                    view.plt.close(fig)
        if len(plots) != len(data["fleet"]["events"]):
            raise ValueError("missing revision plot")
        if event_id is not None:
            import revision_figure
            revision_figure.export(data["fleet"], event_id, stage)
        (stage / "review.html").write_text(dashboard(data, plots, motion), encoding="utf-8")
        stage.rename(dest)


## @brief Verify native rate accounting before displaying saved numerical evidence.
# @param series Diagnostic with its independently checked digest removed.
# @param selected Native result whose identity the diagnostic references.
def verify_rates(series, selected):
    rates = series["rates"] or []
    source = series["source"]
    expected = ([rates[0][0], rates[-1][0]] if rates else None)
    if (source not in ("none", "selected_work", "diagnostic")
            or series["status"] not in ("disabled", "failed", "present")
            or (series["status"] == "present") != bool(rates)
            or (series["status"] == "disabled") != (source == "none" and not series["requested_samples"])
            or series["samples"] != len(rates) or series["interval_s"] != expected
            or len(series["underflow"] or []) != len(rates)
            or len(rates) > series["max_samples"]
            or (source == "diagnostic" and series["requested_samples"] != series["max_samples"])
            or (source == "selected_work" and any(series.get(key) != selected.get(key) for key in
                ("rates", "underflow", "integral_flags", "integral_error", "nc", "peak_s", "rate_work")))):
        raise ValueError("inconsistent saved diagnostic")
    work = series.get("rate_work")
    if work is None:
        if ("attempts" in selected and rates) or (source == "selected_work" and "rate_work" in selected):
            raise ValueError("missing saved diagnostic cost")
        return
    search, window = work["search_s"], work["window_s"]
    if (any(attempt["actual"]["origin_ns"] != work["origin_ns"]
            for attempt in selected.get("attempts", []) if attempt["actual"] is not None)
            or (window is not None and
                (search is None or not search[0] <= window[0] < window[1] <= search[1]))):
        raise ValueError("inconsistent saved diagnostic scope")
    if (source == "none" or not 0 <= work["samples"] <= series["max_samples"] or work["nodes"] < 0
            or (rates and (work["samples"] != len(rates) or work["window_s"] != expected
                           or work["underflow"] != any(series["underflow"])))):
        raise ValueError("inconsistent saved diagnostic cost")


## @brief Verify a trusted saved receipt and reconstruct its optional orbit page without a solver.
# @param row One visible revision with its source, selected evidence and isolated diagnostic.
# @param fleet Scientific and policy settings from the saved report.
# @param motion Output mapping for verified HTML orbit pages.
def restore(row, fleet, motion):
    raw = row["source"].encode("utf-8")
    selected = row["selected_record"]
    series = row["diagnostic"].copy()
    identifier = series.pop("id")
    if (hashlib.sha256(raw).hexdigest() != row["sha256"] or selected["source_sha256"] != row["sha256"]
            or view.digest(selected) != row["selected_sha256"] or view.digest(series) != identifier
            or series["parent"] != row["selected_sha256"]):
        raise ValueError("receipt or calculation digest mismatch")
    header, objects = view.fields(raw)
    if (header["MESSAGE_ID"] != row["message_id"] or selected["tai_minus_utc"] != fleet["tai_minus_utc"]
            or selected["shared"] != fleet["shared"] or selected.get("method") != row["method_code"]
            or view.METHOD.get(selected.get("method"), "Unavailable") != row["method"]
            or (selected["status"] != "present" or view.needs_review(selected)) != row["review"]
            or selected.get("reasons", []) != row["stage_reasons"]
            or view.issues(selected) != row["issues"]
            or header.get("COLLISION_PROBABILITY") != row["provider_pc"]
            or header.get("COLLISION_PROBABILITY_METHOD") != row["provider_method"]
            or any(selected.get(k) != row[k] for k in
                   ("status", "reason", "pc", "miss_m", "cov_m2", "radius_m", "sigma_major_m",
                    "sigma_minor_m", "area95_m2"))):
        raise ValueError("inconsistent saved receipt")
    verify_rates(series, selected)
    if selected.get("cov_m2") is not None:
        record = dict(selected, diagnostic=row["diagnostic"], forced=series["source"] == "diagnostic")
        record.update({k: series[k] for k in ("integral_flags", "nc", "peak_s")})
        event = dict(header=header, objects=objects, cut=fleet["cut"], selected=record, alternative=None)
        motion[row["sha256"]] = view.orbit_page([event])


## @brief Verify a saved review against the caller's trusted digest before offline rendering.
# @param path Private review.json emitted by this example.
# @param expected SHA-256 obtained from a trusted run, independent of the supplied file.
# @return Original scientific record and orbit pages rebuilt exclusively from saved data.
def saved(path, expected):
    import history
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError("saved review digest mismatch")
    data = json.loads(raw, object_pairs_hook=history.unique)
    history.require(data, "fleet")
    fleet = data["fleet"]
    now = history.utc_ns(fleet["as_of"])
    motion, ids, receipts, unresolved = {}, set(), set(), 0
    for event in fleet["events"]:
        if not event["revisions"] or event["id"] in ids:
            raise ValueError("invalid saved event roster")
        ids.add(event["id"])
        numbers = set()
        for row in event["revisions"]:
            if (row["sha256"] in receipts or row["revision"] in numbers
                    or history.utc_ns(row["received"]) > now):
                raise ValueError("invalid saved receipt roster")
            receipts.add(row["sha256"])
            numbers.add(row["revision"])
            restore(row, fleet, motion)
            unresolved += row["status"] != "present"
        if history.schedule(event, event["revisions"], fleet, now) != event:
            raise ValueError("inconsistent event summary")
    if not ids or fleet["complete"] != (unresolved == 0) or fleet["unresolved"] != unresolved:
        raise ValueError("inconsistent fleet summary")
    return data, motion


## @brief Review visible revisions or render a verified saved report.
# @param argv Command arguments, defaulting to the process command line.
# @return Zero after complete publication, nonzero for a rejected report.
def main(argv=None):
    import history
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    sources = parser.add_mutually_exclusive_group(required=True)
    sources.add_argument("--history", type=Path, help="Event and receipt manifest")
    sources.add_argument("--saved-review", type=Path, help="Render a verified review.json offline")
    parser.add_argument("--sha256", help="Trusted digest for --saved-review")
    parser.add_argument("--driver", type=Path, help="Trusted encounter_view binary")
    parser.add_argument("--as-of", help="UTC receipt cutoff override")
    parser.add_argument("--event", help="Visible event ID for an additional revision figure")
    parser.add_argument("--rate-samples", type=int, help="Request a separate rate history per visible CDM")
    parser.add_argument("--out", required=True, type=Path, help="New report directory")
    args = parser.parse_args(argv)
    if args.saved_review:
        if not args.sha256 or any(x is not None for x in (args.driver, args.as_of, args.rate_samples)):
            parser.error("--saved-review requires a digest and cannot enable a new calculation")
    elif not args.driver or args.sha256 is not None:
        parser.error("--history requires --driver and cannot use --sha256")
    try:
        if args.saved_review:
            data, motion = saved(args.saved_review, args.sha256)
        else:
            motion = {}
            data = dict(fleet=history.load(args.history, args.driver, args.as_of, motion, args.rate_samples))
        export(data, args.out, motion, args.event)
    except (OSError, ValueError, KeyError, OverflowError, TypeError, IndexError) as error:
        print(error, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
