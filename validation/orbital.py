## @file orbital.py
# @brief Compare forced and selected native orbital methods with the pinned 53-case workbook.
# @author Watson
"""Record failures, probabilities, counts, decisions and statistical uncertainty separately."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
import json
import math
from pathlib import Path
import struct
import subprocess
from xml.etree import ElementTree
from zipfile import ZipFile

if __package__:
    from . import compare, generate
else:
    import compare
    import generate

## @brief Published relative tolerances for the three stages in PcMultiStep_UnitTest.m.
TOL = (compare.RTOL, .001, .001)
## @brief Inclusive study cuts for explicit branch-by-branch decision checks.
CUTS = (1.e-8, 1.e-7, 1.e-6, 1.e-4)


## @brief Assign an analytical adoption code to its originating stage.
# @param method Named adoption code stored in tenths.
# @return One for plane, two for reduction, three for integration, zero for absent.
def family(method):
    for i, codes in enumerate(((0,), (10,), (20, 25, 26, 36), (30, 35))):
        if method in codes:
            return i
    raise ValueError("invalid analytical adoption code")


## @brief Test a relative-only tolerance against a workbook entry.
# @param x Candidate or missing.
# @param y Reference result.
# @param tol Relative error threshold.
# @return True for a finite estimate inside the inclusive tolerance.
def close(x, y, tol):
    return x is not None and math.isfinite(x) and abs(x-y) <= tol*abs(y)


## @brief Compare one probability or count at binary64 precision without an absolute floor.
# @param actual Native nonnegative quantity or None.
# @param reference Corresponding external quantity or None.
# @param tolerance Relative comparison tolerance, independent of the decision policy.
# @param failure Optional native stage reason distinguishing positive underflow from absence.
# @return Numerical errors, exact bits and both sides of every inclusive cut.
def measure(actual, reference, tolerance, failure=None):
    if any(x is not None and (not math.isfinite(x) or x < 0) for x in (actual, reference)):
        raise ValueError("invalid probability or count")
    bits = [None if x is None else struct.pack(">d", x).hex() for x in (reference, actual)]
    known = None not in bits
    cuts = [dict(cut=cut, actual=None if actual is None else actual >= cut,
                 reference=None if reference is None else reference >= cut) for cut in CUTS]
    state = ("positive_underflow" if failure == "pc.6" else
             "absent" if actual is None else "zero" if actual == 0 else "positive")
    within = None if reference is None else (
        close(actual, reference, tolerance) if actual is not None or failure else None)
    errors = compare.bit_metrics(*bits) if known else dict(
        absolute_error=None, relative_error=None, ulp_distance=None, xor_hex=None)
    return dict(actual=actual, reference=reference, actual_hex=bits[1], reference_hex=bits[0],
                state=state, identical=bits[0] == bits[1] if known else None, **errors,
                relative_tolerance=tolerance, within=within, cuts=cuts,
                decisions_match=all(c["actual"] == c["reference"] for c in cuts) if known else None)


## @brief Read the published values after the entire archive has been checked.
# @param data Verified workbook bytes.
# @param cases Verified row and message mapping.
# @return Reference records keyed by sheet number.
def workbook(data, cases):
    with ZipFile(BytesIO(data)) as archive:
        strings = ["".join(node.itertext()) for node in
                   ElementTree.fromstring(archive.read("xl/sharedStrings.xml"))]
        sheet = ElementTree.fromstring(archive.read("xl/worksheets/sheet1.xml"))
    records = {}
    for row in sheet.find("{*}sheetData"):
        n = int(row.get("r"))
        values = {}
        for cell in row:
            value = cell.findtext("{*}v")
            values[cell.get("r").rstrip("0123456789")] = (
                strings[int(value)] if cell.get("t") == "s" else value)
        if n == 1:
            if [values[k] for k in "AJKLMNOPQR"] != [
                    "Conjunction_ID", "Pc2D", "Nc2D", "Nc3D", "PcSDMC", "PcSDMCLo",
                    "PcSDMCHi", "ViolationsPc2D", "ViolationsNc2D", "ViolationsNc3D"]:
                raise ValueError("unexpected workbook layout")
            continue
        if n in records or n not in cases or values["A"] != cases[n][0]:
            raise ValueError("wrong worksheet mapping")
        records[n] = dict(stages=[float(values[k]) for k in "JKL"],
                          flags=[int(values[k]) for k in "PQR"],
                          sample=[float(values[k]) for k in "MNO"],
                          counts=[int(float(values[k])) for k in "TU"])
    if records.keys() != cases.keys():
        raise ValueError("incomplete workbook")
    return records


## @brief Decode one driver response, retaining missing estimates as missing.
# @param text Standard output of the native executable.
# @param key Required provider message ID.
# @param trials Predeclared sample count, zero for no sampling.
# @return Stage, adoption and optional empirical records.
def parse(text, key, trials):
    fields = text.split()
    attempted = None
    if fields and fields[-1].startswith("attempted="):
        bits = fields.pop().partition("=")[2]
        if len(bits) != 4 or not set(bits) <= {"0", "1"}:
            raise ValueError("invalid stage attempt record")
        attempted = [bit == "1" for bit in bits]
    if len(text.splitlines()) != 1 or len(fields) != (21 if trials else 14) or fields[0] != key:
        raise ValueError(f"{key} invalid driver record")
    values = [None if x == "-" else float(x) for x in fields[1:]]
    if not all(x is None or math.isfinite(x) for x in values):
        raise ValueError("nonfinite orbital output")
    method, review = int(fields[1]), int(fields[2])
    family(method)
    actual = dict(method=method, review=bool(review), adopted=values[2], attempted=attempted,
                  stages=[values[i] for i in (3, 5, 9)],
                  raw_nc=[values[7], values[11]],
                  flags=[values[i] for i in (4, 6, 10)],
                  work=[int(fields[i]) for i in (9, 13)])
    if review not in (0, 1) or not all(x is None or 0 <= x <= 1
                                      for x in actual["stages"]+[actual["adopted"]]):
        raise ValueError("invalid orbital response")
    for i, count in enumerate(actual["raw_nc"]):
        pc = actual["stages"][i+1]
        if (count is None) != (pc is None) or (count is not None and min(1, count) != pc):
            raise ValueError("inconsistent count and capped estimate")
    if trials:
        hits, total = map(int, fields[14:16])
        lo, hi, target, start, stop = values[15:]
        if (total != trials or not 0 <= lo <= hits/total <= hi <= 1 or not start < stop
                or target not in (0, 1)):
            raise ValueError("invalid empirical evidence")
        actual.update(counts=[hits, total], central=[lo, hi], meets_target=bool(target),
                      window=[start, stop])
    return actual


## @brief Apply the pinned CARA two-sample test with one added success and one added failure.
# @param first Independent pair of integer hits and trials.
# @param second Reference pair of integer hits and trials.
# @return Two-sided Gaussian p-value using the sum of the estimated sampling variances.
def proportions(first, second):
    values = []
    variance = 0.
    for hits, trials in (first, second):
        if type(hits) is not int or type(trials) is not int or trials <= 0 or not 0 <= hits <= trials:
            raise ValueError("invalid Bernoulli counts")
        value = (hits + 1)/(trials + 2)
        values.append(value)
        variance += value*(1-value)/(trials + 2)
    return math.erfc(abs(values[0]-values[1])/math.sqrt(2*variance))


## @brief Compare inclusive threshold decisions and exact execution evidence when available.
# @param actual Measured analytical adoption, forced values and attempted stages.
# @param ref Independent reference. The workbook lacks exact implementation and attempt codes.
# @return Flips per calculation and optional trace comparisons. Missing evidence stays unknown.
def decisions(actual, ref):
    idx = 0 if not ref["flags"][0] else 1 if not ref["flags"][1] else 2
    flips, numerical = {}, {}
    for i, label in enumerate(("plane", "reduced", "integrated", "selected")):
        value = actual["adopted"] if i == 3 else actual["stages"][i]
        expected = ref["stages"][idx if i == 3 else i]
        numerical[label] = measure(value, expected, TOL[idx if i == 3 else i])
        flips[label] = None if value is None else [
            cut for cut in CUTS if (value >= cut) != (expected >= cut)]
    method, attempted = ref.get("method"), ref.get("attempted")
    return dict(flips=flips, numerical=numerical,
                exact_method=None if method is None else actual["method"] == method,
                attempts=None if attempted is None else actual["attempted"] == attempted)


## @brief Score all numerical and applicable categorical outcomes independently.
# @param actual Parsed observations.
# @param ref Published values and violation bits.
# @return Comparison booleans for one encounter.
def score(actual, ref):
    i = 0 if not ref["flags"][0] else 1 if not ref["flags"][1] else 2
    routed = family(actual["method"]) == i+1
    result = dict(route=routed, review=actual["review"] == bool(ref["flags"][i]),
                  selected=routed and close(actual["adopted"], ref["stages"][i], TOL[i]))
    for n, name in enumerate(("plane", "reduced", "integrated")):
        result[name] = close(actual["stages"][n], ref["stages"][n], TOL[n])
        flags = actual["flags"][n]
        result[name+"_violation"] = flags is not None and bool(flags) == bool(ref["flags"][n])
        result[name+"_bits"] = flags == ref["flags"][n]
    if "central" in actual:
        lo, hi = actual["central"]
        estimate, lower, upper = ref["sample"]
        result.update(overlap=hi >= lower and lo <= upper, contains=lo <= estimate <= hi,
                      precision=actual["meets_target"],
                      proportions=proportions(actual["counts"], ref["counts"]) > .001)
    return result


## @brief Count plane values that agree with the workbook at the reference integration tolerance.
#
# The strict scores keep the 1e-12 plane tolerance. This record applies compare.agrees() to the
# forced plane values and to the selections for which the workbook adopts the plane. A selected
# Hall count keeps its own tolerance.
# @param rows Scored worksheet rows.
# @return Agreeing forced and selected values, the plane selections and their largest difference.
def agreement(rows):
    plane = selected = chosen = 0
    largest = 0.
    for row in rows:
        ref, actual, passed = row["reference"], row["actual"], row["passed"]
        expected, forced = ref["stages"][0], actual["stages"][0]
        plane += forced is not None and compare.agrees(expected, forced)
        if ref["flags"][0]:
            selected += passed["selected"]
            continue
        chosen += 1
        if passed["route"] and actual["adopted"] is not None:
            selected += compare.agrees(expected, actual["adopted"])
            largest = max(largest, abs(actual["adopted"] - expected) / expected)
    return dict(relative_tolerance=compare.AGREEMENT_RTOL,
                absolute_tolerance=compare.AGREEMENT_ATOL, plane=plane, selected=selected,
                plane_selections=chosen, largest_plane_selection_difference=largest)


## @brief Design a fixed cohort before running any trials, aiming for 2,000 expected hits.
# @param records Pinned workbook records by sheet row.
# @param cap Largest affordable trial count for one case.
# @return Planned sample sizes and all deferred rows with their original costs.
def precision_design(records, cap):
    if not 1 <= cap < 2**35:
        raise ValueError("invalid precision cap")
    sizes, deferred = {}, {}
    for n, record in records.items():
        estimate = record["sample"][0]
        if not 0 < estimate <= 1:
            raise ValueError("invalid design probability")
        trials = math.ceil(2000/estimate)
        (sizes if trials <= cap else deferred)[n] = trials
    if not sizes:
        raise ValueError("no study fits the requested cap")
    return sizes, deferred


## @brief Verify the immutable study inputs and their worksheet ordering.
# @param args Handoff and external fixture directories.
# @return Case identifiers, file checksums and reference observations.
def inputs(args):
    cases = generate.requests(args.handoff, args.fixtures)
    digests = {line.split()[1]: line.split()[0] for line in
               compare.reference_bytes(args.handoff/"experiments/replay/fixtures.sha256",
                                       compare.MANIFEST_SHA256).decode().splitlines()}
    refs = workbook(compare.reference_bytes(args.fixtures/generate.WORKBOOK,
                                             digests[generate.WORKBOOK]), cases)
    return cases, digests, refs


## @brief Run the independently hashed CDMs in isolated native processes.
# @param args Driver, input paths, fixed trial count and worker limit.
# @return All observations with a count for each comparison.
def audit(args):
    cases, digests, refs = inputs(args)
    sizes, deferred = {}, {}
    if args.precision_cap is not None:
        sizes, deferred = precision_design(refs, args.precision_cap)

    ## @brief Process one independently rehashed study at its predeclared seed.
    # @param n Worksheet row.
    # @return Observations and applicable scores.
    def evaluate(n):
        key = cases[n][0]
        filename = key+".cdm"
        data = compare.reference_bytes(args.fixtures/filename, digests[filename])
        seed = 0x434A4B00+n
        trials = args.trials
        if args.confirm:
            trials = 524288
            seed = 0x434A4B010000+n
        if args.focus:
            trials = {2: 3200000, 3: 460000, 26: 13000000}[n]
            seed = 0x56414C00+n
        if sizes:
            trials = sizes[n]
            seed = 0x434A4B020000+n
        command = [str(args.driver.resolve()), str(trials), str(seed)]
        process = subprocess.run(command, input=data, capture_output=True,
                                 timeout=max(1800, trials/10000))
        if process.returncode:
            raise RuntimeError(f"row {n} driver exit {process.returncode} {process.stderr!r}")
        actual = parse(process.stdout.decode(), key, trials)
        if trials:
            actual["p_value"] = proportions(actual["counts"], refs[n]["counts"])
        comparison = decisions(actual, refs[n])
        passed = score(actual, refs[n])
        for name in ("exact_method", "attempts"):
            if comparison[name] is not None:
                passed[name] = comparison[name]
        return dict(row=n, key=key, seed=seed, reference=refs[n], actual=actual,
                    decisions=comparison, passed=passed)

    order = [2, 3, 26] if args.focus else sorted(cases)
    if sizes:
        order = sorted(sizes, key=sizes.get, reverse=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        rows = sorted(pool.map(evaluate, order), key=lambda r: r["row"])
    totals = {k: sum(row["passed"][k] for row in rows) for k in rows[0]["passed"]
              if all(k in row["passed"] for row in rows)}
    trials = "focus" if args.focus else 524288 if args.confirm else args.trials
    return dict(total=len(rows), coordinates="equinoctial", confidence=.9999, tolerances=TOL, cuts=CUTS,
                trials=sizes or trials, deferred=deferred, summary=totals,
                agreement=agreement(rows), rows=rows)


## @brief Save every comparison and return failure for any deterministic discrepancy.
# @return Zero on full agreement, one for discrepancies, two for invalid options.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("driver", "handoff", "fixtures", "output"):
        parser.add_argument(name, type=Path)
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--trials", type=int, default=0)
    choice.add_argument("--confirm", action="store_true",
                        help="independent two-sample study at 524288 trials on all 53 cases")
    choice.add_argument("--focus", action="store_true", help="fixed precision study on rows 2, 3, 26")
    choice.add_argument("--precision-cap", type=int, metavar="N",
                        help="run all cases requiring at most N trials for 2000 expected hits")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.trials < 0 or not 1 <= args.workers <= 64:
        parser.error("invalid trial or worker count")
    report = audit(args)
    args.output.write_text(json.dumps(report, allow_nan=False, indent=2)+"\n")
    print(report["summary"])
    if report["deferred"]:
        print("Deferred rows", len(report["deferred"]), "trials", sum(report["deferred"].values()))
    for row in report["rows"]:
        trace = row["decisions"]
        if (not all(row["passed"].values()) or trace["exact_method"] is False or
                trace["attempts"] is False or any(
                    cuts is None or cuts for cuts in trace["flips"].values())):
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
