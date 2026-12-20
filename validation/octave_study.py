#!/usr/bin/env python3
## @file octave_study.py
# @brief Run or reuse two pinned GNU Octave captures and compare the original analytical calls.
# @author Watson
"""Compare native orbital calculations to NASA CARA under GNU Octave without a MATLAB runtime."""
import argparse
import json
from pathlib import Path
import tempfile

if __package__:
    from . import capture, compare, release
else:
    import capture
    import compare
    import release


## @brief Count known comparison outcomes, excluding any unobserved fields from both totals.
# @param values Iterable of pass, fail or unknown results.
# @return Number matched and number compared.
def count(values):
    known = [v for v in values if v is not None]
    return dict(matched=sum(known), compared=len(known))


## @brief Compare disk masses and uncapped Hall counts over each stage's measured cases.
# @param calls Per-case comparisons of one invocation.
# @return Agreement counts by stage with no credit for an unobserved quantity.
def stages(calls):
    values = {}
    for call in calls:
        for stage in call.get("stages", []):
            name = stage["name"]
            field = "pc" if name == "plane" else "nc"
            values.setdefault(name, []).append(stage.get(field, {}).get("within"))
    return {name: count(observed) for name, observed in values.items()}


## @brief Count observed outcomes only, retaining the denominator for each separate claim.
# @param calls Per-case comparisons of the same automatic invocation.
# @return Agreement counts for exact code, adopted numerical result and four inclusive cuts.
def selection(calls):
    values = [row["adopted"] for row in calls if row.get("adopted") is not None]
    decisions = [cut for value in values for cut in value["cuts"]
                 if cut["actual"] is not None and cut["reference"] is not None]
    return dict(code=count(row.get("checks", {}).get("code") for row in calls),
                value=count(value["within"] for value in values),
                thresholds=count(cut["actual"] == cut["reference"] for cut in decisions))


## @brief Keep the two profiles independent so a failed decoder does not hide plane evidence.
# @param args Driver, case data, and either a local package or existing capture directories.
# @param folder Fresh private destination for reports.
# @param mode Plane or full capture profile.
# @return Execution status and observed agreement counts, including any failures.
def evaluate(args, folder, mode):
    source = (args.captures or folder) / mode
    if args.captures is None:
        capture.capture(argparse.Namespace(
            handoff=args.handoff, cara=args.cara, output=source, engine="octave", mode=mode,
            octave_datatypes=args.datatypes if mode == "full" else None))
    report = compare.native(argparse.Namespace(
        handoff=args.handoff, fixtures=args.cara / "DataFiles/PcTestCaseCDMs",
        reference=source, engine="octave", mode=mode, driver=args.driver, workers=1))
    path = folder / ("native-" + mode + ".json")
    release.save(path, report)
    result = dict(status=report["status"], report_sha256=compare.digest(path.read_bytes()),
                  capture=report.get("runtime", {}).get("status"), cases=report.get("count", 0))
    if "error" in report:
        result["error"] = report["error"]
    for i, name in enumerate(capture.MODES[mode][1:]):
        calls = [r["checks"][i] for r in report.get("records", []) if r["checks"]]
        result[name] = dict(stages=stages(calls))
        if name in ("rawDefault", "crossOff"):
            result[name].update(selection(calls))
    return result


## @brief Run the offline Octave comparison without authorizing a MATLAB or release claim.
# @param argv Command arguments, defaulting to the process arguments.
# @return Standard comparison status with disagreement, unavailable and invalid kept distinct.
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for name in ("handoff", "cara", "driver", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--datatypes", type=Path, help="original datatypes 1.6.3 source tarball")
    source.add_argument("--captures", type=Path, help="existing directory containing plane and full")
    args = parser.parse_args(argv)
    args.output.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(prefix="octave-", dir=args.output)).resolve()
    checks = {}
    for mode in capture.MODES:
        try:
            checks[mode] = evaluate(args, root, mode)
        except compare.ReferenceUnavailable as exc:
            checks[mode] = dict(status="reference_unavailable", error=str(exc))
        except capture.CaptureFailed as exc:
            checks[mode] = dict(status="driver_failed", error=str(exc))
        except release.INVALID as exc:
            checks[mode] = dict(status="invalid", error=str(exc))
    status = release.outcome(checks, capture.MODES)
    result = dict(status=status, engine="octave", diagnostic_only=True,
                  directory=str(root), cara_commit=compare.CARA_COMMIT, checks=checks)
    release.save(root / "summary.json", result)
    print(json.dumps(result, sort_keys=True, indent=2))
    return compare.EXIT[status]


if __name__ == "__main__":
    raise SystemExit(main())
