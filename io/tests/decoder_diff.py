## @file decoder_diff.py
# @brief Separate decimal decoding effects from kernel changes on the pinned 53 messages.
# @author Watson
"""Run both validation builds. Replay SI spellings with the original binary as a control."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import re
import struct
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "validation"))
import compare
import native_trace
import orbital

## @brief Only the six Cartesian state fields on each pinned object are in kilometers.
COMPONENT = re.compile(rb"(?m)^([XYZ](_DOT)?[ \t]*=[ \t]*)([^ \t\r\n]+)[ \t]+\[km(/s)?\]")


## @brief Render a binary64 value as sixteen hexadecimal digits.
# @param value Finite driver number or independently rounded SI value.
# @return Big-endian IEEE 754 encoding.
def bits(value):
    return struct.pack(">d", value).hex()


## @brief Convert the original km tokens into exact SI strings using decimal tuples.
# @param raw Hash-verified KVN document.
# @return Independently converted bytes and a raw component inventory.
def si_control(raw):
    originals = {}
    expected = [f"{kind}{obj}.{axis}" for obj in (1, 2) for kind in "rv" for axis in (1, 2, 3)]

    ## @brief Replace the dimensional token while preserving all other KVN fields.
    # @param match One position or velocity with explicit units.
    # @return SI token and units bound to the same object and component.
    def replace(match):
        name, rate, numeral, suffix = match.groups()
        field = expected[len(originals)]
        if (bool(rate) != bool(suffix) or bool(rate) != field.startswith("v") or
                name[0] != b"XYZ"[int(field[-1])-1]):
            raise ValueError("unexpected state order or dimension")
        token = numeral.decode("ascii")
        sign, digits, power = Decimal(token).as_tuple()
        si = Decimal((sign, digits, power+3))
        originals[field] = dict(token=token, unit="km/s" if rate else "km",
                                decimal_si=str(si), original=bits(float(token)*1000),
                                normalized=bits(float(si)))
        return name + str(si).encode("ascii") + (b" [m/s]" if rate else b" [m]")

    result = COMPONENT.sub(replace, raw)
    if list(originals) != expected:
        raise ValueError("incomplete Cartesian state")
    return result, originals


## @brief Attach comparisons to each attempted stage and to the final adoption.
# @param call One full selector trace parsed by the frozen trace protocol.
# @return Trace including the four inclusive policy comparisons or explicit absence.
def decisions(call):
    for record in [call, *call["stages"]]:
        value = record["pc"]
        record["cuts"] = [None if value is None else value >= cut for cut in orbital.CUTS]
    return call


## @brief Compare all observations without skipping same-valued cases or absent results.
# @param args Frozen and revised drivers, pinned handoff and corpus, and fresh output path.
# @return True only for exact agreement with the independent SI replay.
def run(args):
    cases, digests, _ = orbital.inputs(args)
    drivers = {name: compare.digest(driver.read_bytes())
               for name, driver in [("frozen", args.frozen), ("revised", args.revised)]}
    args.output.mkdir()
    changed, methods, mismatches, roster = [], [], [], []
    for n, (key, _) in sorted(cases.items()):
        filename = key + ".cdm"
        raw = compare.reference_bytes(args.fixtures / filename, digests[filename])
        si, fields = si_control(raw)
        old = native_trace.run(args.frozen, raw, key, "full")
        new = native_trace.run(args.revised, raw, key, "full")
        control = native_trace.run(args.frozen, si, key, "full")
        identity = dict(row=n, message=key, sha256=digests[filename])
        if json.dumps(new, sort_keys=True) != json.dumps(control, sort_keys=True):
            mismatches.append(dict(row=n, failure="independent_si_replay", control=control))
        changed_names = []
        for field, reference in fields.items():
            before, after = (bits(trace["decoded"][field]) for trace in (old, new))
            if before != reference["original"] or after != reference["normalized"]:
                mismatches.append(dict(row=n, failure="rounding", field=field, **reference))
            if before != after:
                changed_names.append(field)
                changed.append(dict(**identity, field=field, **reference,
                                    original_bits=before, normalized_bits=after))
        derived = {name: [bits(old["decoded"][name]), bits(value)]
                   for name, value in new["decoded"].items()
                   if name.startswith(("C", "Gvec")) and bits(old["decoded"][name]) != bits(value)}
        roster.append(dict(**identity, si_control_sha256=compare.digest(si),
                           changed=changed_names, transformed=derived))
        if not changed_names and old != new:
            mismatches.append(dict(row=n, failure="changed_without_state_delta"))
        for before, after in zip(old["calls"], new["calls"]):
            if (before["name"] != after["name"] or before["status"] != "returned" or
                    after["status"] != "returned"):
                mismatches.append(dict(row=n, failure="missing_call"))
            methods.append(dict(**identity, call=before["name"],
                                original=decisions(before), normalized=decisions(after)))
    if len(methods) != 159 or len(roster) != 53:
        raise ValueError("expected 159 selector calls across the 53 worksheet rows")
    if not changed:
        mismatches.append(dict(failure="no_unit_effect_on_pinned_corpus"))
    for name, rows in [("fields", changed), ("methods", methods), ("roster", roster)]:
        with (args.output / (name+".jsonl")).open("w") as out:
            for row in rows:
                print(json.dumps(row, sort_keys=True, allow_nan=False), file=out)
    report = dict(drivers=drivers, cuts=orbital.CUTS, fields=len(changed), calls=len(methods),
                  rows=[r["row"] for r in roster if r["changed"]],
                  mismatches=mismatches, status="FAIL" if mismatches else "PASS")
    for field in ("pc", "code", "review", "cuts"):
        report["changed_"+field] = sum(r["original"][field] != r["normalized"][field]
                                       for r in methods)
    for field in ("pc", "flags", "reason", "cuts"):
        report["changed_stage_"+field] = sum(
            a[field] != b[field] for r in methods
            for a, b in zip(r["original"]["stages"], r["normalized"]["stages"]))
    text = json.dumps(report, sort_keys=True, indent=2, allow_nan=False)
    (args.output / "summary.json").write_text(text+"\n")
    print(text)
    return not mismatches


## @brief Parse paths for the two isolated builds and mandatory external corpus.
# @return Zero when every changed field and stage is accounted for.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("frozen", "revised", "handoff", "fixtures", "output"):
        parser.add_argument(name, type=Path)
    return 0 if run(parser.parse_args()) else 1


if __name__ == "__main__":
    sys.exit(main())
