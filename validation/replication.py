## @file replication.py
# @brief Preregister and replay a small independent orbital sampling experiment on four pinned rows.
# @author Watson
"""Measure reproducibility under reordered and interrupted dispatch. Never edit the stopped study."""
import argparse
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path
import subprocess

if __package__:
    from . import cohort, cohort_audit, compare, orbital, parity_141560e as parity
else:
    import cohort
    import cohort_audit
    import compare
    import orbital
    import parity_141560e as parity

## @brief One frequent-event control, the two unscored rows and the historical failure.
ROWS = (3, 41, 42, 45)
## @brief A fixed small sample per row with a deliberately short final shard.
BUDGET = 8193
## @brief Equal-tailed Bonferroni allocation with family noncoverage at most 0.0001.
TAIL = Decimal("0.0001")/(2*len(ROWS))


## @brief Freeze disjoint, deterministic sample streams before any driver invocation.
# @param driver_hash SHA-256 of the native orbital executable.
# @return Complete pilot population, study assumptions and comparison rules.
def design(driver_hash):
    roster = parity.roster()
    cases = []
    for n in ROWS:
        item = roster[n]
        shards = [dict(start=start, stop=min(start+4096, BUDGET),
                       seed=0x434B503100000000+(batch << 16)+n)
                  for batch, start in enumerate(range(0, BUDGET, 4096))]
        cases.append(dict(row=n, message=item["message"], cdm=item["cdm"],
                          workbook_reference=item["reference"], shards=shards))
    return dict(study="conjkit.sdmc.pilot/v1", driver=driver_hash, roster=parity.PIN,
                model="two-body SDMC, independent Gaussian equinoctial errors, source hard-body radius",
                event="any overlap on the native sample window, including initial occupation",
                stream="Philox4x32-10, independent keys, zero-based local counters [0, stop-start)",
                independence="Bernoulli draws assumed independent within each row. Replays reuse draws.",
                stopping="Fixed counts. Abort on any failed draw, missing interval or changed evidence.",
                objective="Exact repeatability with reordered and restarted dispatch",
                comparison="No equivalence, clearance or historical replacement",
                marginal="central 99.99% from the driver",
                simultaneous="central Clopper-Pearson with Bonferroni allocation",
                family_noncoverage="0.0001", one_sided_zero_hit_noncoverage="0.05",
                precision="positive fraction and both simultaneous radii <= 10% of that fraction",
                rows=cases)


## @brief Encode a plan deterministically so types and the entire policy participate in its identity.
# @param plan Predeclared protocol.
# @return Canonical JSON bytes.
def encode(plan):
    return (json.dumps(plan, indent=2, sort_keys=True, allow_nan=False)+"\n").encode()


## @brief Write a new pre-registration record without executing any trials.
# @param driver Trusted native binary.
# @param path Unused plan path.
# @return Digest for independent retention.
def freeze(driver, path):
    raw = encode(design(compare.digest(driver.read_bytes())))
    with path.open("xb") as stream:
        stream.write(raw)
    return compare.digest(raw)


## @brief Refuse any substitute image, altered design, new population or enlarged budget.
# @param driver Native image to use.
# @param path Previously published plan.
# @param pin Independently recorded digest.
# @return Validated plan.
def read_plan(driver, path, pin):
    raw = path.read_bytes()
    if compare.digest(raw) != pin:
        raise ValueError("untrusted pilot digest")
    expected = design(compare.digest(driver.read_bytes()))
    if raw != encode(expected):
        raise ValueError("changed pilot design or binary")
    return expected


## @brief Calculate a one-sided 95 percent zero-hit limit rounded outward to binary64.
# @param n Number of Bernoulli trials.
# @return Upper probability endpoint, never a clearance finding.
def zero_upper(n):
    if type(n) is not int or not 0 < n < 2**35:
        raise ValueError("invalid trial count")
    with localcontext() as ctx:
        ctx.prec = 85
        exact = 1-Decimal(".05")**(Decimal(1)/n)
        upper = float(exact)
        return math.nextafter(upper, 1.) if Decimal(upper) < exact else upper


## @brief Invert both inclusive binomial tails to adjacent binary64 endpoints.
# @param hits Observed successes.
# @param trials Predeclared pilot count, bounded to the tested small-count regime.
# @return Outward two-sided limits for the predeclared family.
def simultaneous(hits, trials):
    if type(hits) is not int or type(trials) is not int or not 0 <= hits <= trials <= BUDGET or not trials:
        raise ValueError("invalid pilot counts")

    ## @brief Search for the outermost adjacent pair bracketing one cumulative tail.
    # @param lower Select the increasing right tail for the lower limit.
    # @return Endpoint on the conservative side of the target.
    def endpoint(lower):
        left, right = 0., 1.
        while math.nextafter(left, right) != right:
            mid = (left+right)*.5
            small = cohort_audit.binomial(hits, trials, Decimal(mid))[int(lower)] <= TAIL
            if small == lower:
                left = mid
            else:
                right = mid
        return left if lower else right

    return (0. if not hits else endpoint(True), 1. if hits == trials else endpoint(False))


## @brief Compare individual and pooled results from serial, reverse and interrupted schedules.
# @param driver Absolute native executable path.
# @param version Pinned binary digest.
# @param row Frozen row identity and shard list.
# @param data Source bytes from the pinned archive.
# @param folder Private fresh experiment directory shared by the four rows.
# @return One set of counts with checked per-shard hashes. Replays never increase sample size.
def rehearse(driver, version, row, data, folder):
    if compare.digest(data) != row["cdm"]:
        raise ValueError("unexpected pilot CDM")
    n = row["row"]
    tasks = [(i, shard["stop"]-shard["start"], shard["seed"])
             for i, shard in enumerate(row["shards"])]
    serial = list(range(len(tasks)))
    paths = [f"row-{n:02d}-{i:05d}.json" for i in serial]
    pool, digests = None, None
    for name, order in (("serial", serial), ("reverse", serial[::-1]), ("restart", serial)):
        destination = folder/name
        destination.mkdir(exist_ok=True)
        if any((destination/file).exists() for file in paths):
            raise FileExistsError("expected a new pilot directory")

        ## @brief Execute a predeclared task or reread its sealed checkpoint after interruption.
        # @param i Ordinal within this pilot row.
        # @return Verified task and driver result.
        def execute(i):
            return cohort.block(driver, version, destination, n, row["message"], data, tasks[i])

        if name == "restart":
            execute(0)  # Discard returned state. Only the saved first checkpoint survives.
        blocks = [execute(i) for i in order]
        if compare.digest(driver.read_bytes()) != version:
            raise ValueError("changed pilot driver")
        result = cohort.pool(driver, tasks, blocks)
        current = [compare.digest((destination/file).read_bytes()) for file in paths]
        if pool is not None and (current != digests or result != pool):
            raise ValueError(f"replay mismatch for row {n} under {name}")
        pool, digests = result, current
    hits, count = pool["counts"]
    if count != BUDGET:
        raise ValueError("incomplete pilot sample")
    lo, hi = simultaneous(hits, count)
    point = hits/count
    return dict(row=n, counts=pool["counts"], window_s=pool["window"],
                marginal=pool["central"], simultaneous=[lo, hi],
                zero_upper_95=zero_upper(count) if hits == 0 else None,
                precision=hits > 0 and max(point-lo, hi-point) <= point/10,
                checkpoint_sha256=digests, clearance=False)


## @brief Validate the plan and all source data before running the first task.
# @param args Supplied source paths, frozen plan and separate fresh destination.
# @return A repeatability report with a separate precision outcome.
def run(args):
    driver = args.driver.resolve()
    plan = read_plan(driver, args.plan, args.sha256)
    cases, hashes, refs = orbital.inputs(args)
    inputs = []
    for item in plan["rows"]:
        n = item["row"]
        name = item["message"]+".cdm"
        if (cases[n][0] != item["message"] or hashes[name] != item["cdm"]
                or parity.reference_hash(refs[n]) != item["workbook_reference"]):
            raise ValueError(f"pilot input mismatch on row {n}")
        inputs.append(compare.reference_bytes(args.fixtures/name, item["cdm"]))
    args.out.mkdir(parents=True)
    rows = [rehearse(driver, plan["driver"], r, data, args.out)
            for r, data in zip(plan["rows"], inputs)]
    report = dict(plan_sha256=args.sha256, study=plan["study"], repeatable=True,
                  distinct_trials=BUDGET*len(rows), schedules=["serial", "reverse", "restart"],
                  precision=all(row["precision"] for row in rows), rows=rows,
                  historical_equivalence=None, clearance=False)
    cohort.save(args.out/"pilot.json", report)
    return report


## @brief Recount authenticated checkpoints independently of the pooling and restart code.
# @param folder One completed dispatch schedule.
# @param row Independently verified pilot design entry.
# @param image Required driver SHA-256.
# @param digests Per-shard hashes from the separately pinned report.
# @return Counts and sampling window reconstructed in ordinal order.
def recount(folder, row, image, digests):
    hits = trials = 0
    window = None
    if len(digests) != len(row["shards"]):
        raise ValueError("incomplete pilot inventory")
    for i, spec in enumerate(row["shards"]):
        count = spec["stop"]-spec["start"]
        if spec["start"] != trials or count <= 0:
            raise ValueError("incomplete pilot domain")
        raw = (folder/f"row-{row['row']:02d}-{i:05d}.json").read_bytes()
        if compare.digest(raw) != digests[i]:
            raise ValueError("pilot checkpoint digest mismatch")
        record = json.loads(raw, object_pairs_hook=parity.unique)
        identity = dict(driver=image, cdm=row["cdm"], row=row["row"], batch=i, count=count,
                        seed=spec["seed"], confidence=.9999)
        line = record["output"]
        if (encode(record["identity"]) != encode(identity) or
                record["checksum"] != cohort.checksum(identity, line)):
            raise ValueError("pilot checkpoint identity mismatch")
        result = orbital.parse(line, row["message"], count)
        if window is not None and window != result["window"]:
            raise ValueError("different sampling windows")
        window = result["window"]
        hits += result["counts"][0]
        trials += result["counts"][1]
    if trials != BUDGET:
        raise ValueError("incomplete pilot domain")
    return [hits, trials], window


## @brief Check both sides of the marginal tail bracket using independent Decimal sums.
# @param hits Recovered numerator.
# @param trials Recovered denominator.
# @param interval Proposed equal-tailed 99.99 percent limits.
def check_marginal(hits, trials, interval):
    a, b = interval
    if not 0 <= a <= hits/trials <= b <= 1:
        raise ValueError("invalid marginal interval")
    for bound, side in ((a, 1), (b, 0)):
        if hits == (0 if side else trials):
            continue
        outer = cohort_audit.binomial(hits, trials, Decimal(bound))[side]
        inner = cohort_audit.binomial(hits, trials, Decimal(math.nextafter(bound, hits/trials)))[side]
        if not outer <= Decimal(1-(1+.9999)/2) < inner:
            raise ValueError("invalid marginal endpoint")


## @brief Verify a pinned pilot report and all three schedules without starting the native driver.
# @param args Trusted program image, frozen plan, saved dispatch root and two independent digests.
# @return The verified report, including any failed precision targets.
def verify(args):
    plan = read_plan(args.driver, args.plan, args.sha256)
    raw = (args.out/"pilot.json").read_bytes()
    if compare.digest(raw) != args.report_sha256:
        raise ValueError("untrusted pilot report")
    result = json.loads(raw, object_pairs_hook=parity.unique)
    schedules = ["serial", "reverse", "restart"]
    if (result["study"] != plan["study"] or result["plan_sha256"] != args.sha256 or
            result["schedules"] != schedules or result["repeatable"] is not True or
            result["distinct_trials"] != BUDGET*len(ROWS) or result["clearance"] is not False or
            result["historical_equivalence"] is not None or
            tuple(r["row"] for r in result["rows"]) != ROWS):
        raise ValueError("incorrect pilot summary")
    files = {f"row-{r['row']:02d}-{i:05d}.json" for r in plan["rows"]
             for i in range(len(r["shards"]))}
    for name in schedules:
        if {f.name for f in (args.out/name).iterdir()} != files:
            raise ValueError("unexpected checkpoint inventory")
    for row, observed in zip(plan["rows"], result["rows"]):
        for name in schedules:
            counts, window = recount(args.out/name, row, plan["driver"], observed["checkpoint_sha256"])
            if counts != observed["counts"] or window != observed["window_s"]:
                raise ValueError("pilot summary differs from checkpoints")
        hits, count = counts
        check_marginal(hits, count, observed["marginal"])
        a, b = simultaneous(hits, count)
        point = hits/count
        precision = hits > 0 and max(point-a, b-point) <= point/10
        if (observed["simultaneous"] != [a, b] or observed["precision"] is not precision or
                observed["zero_upper_95"] != (zero_upper(count) if not hits else None) or
                observed["clearance"] is not False):
            raise ValueError("incorrect pilot decision")
    if result["precision"] is not all(row["precision"] for row in result["rows"]):
        raise ValueError("incorrect pilot precision claim")
    return result


## @brief Preregister the small study or test deterministic replication against the recorded digest.
# @return Zero only on successful registration or exact deterministic replay.
def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    commands = parser.add_subparsers(dest="action", required=True)
    for name in ("freeze", "run", "verify"):
        command = commands.add_parser(name, allow_abbrev=False)
        command.add_argument("driver", type=Path)
        command.add_argument("plan", type=Path)
        if name != "freeze":
            command.add_argument("--sha256", required=True)
            command.add_argument("--out", type=Path, required=True)
        if name == "verify":
            command.add_argument("--report-sha256", required=True)
        if name == "run":
            for flag in ("handoff", "fixtures"):
                command.add_argument("--"+flag, type=Path, required=True)
    args = parser.parse_args()
    try:
        if args.action == "freeze":
            print(freeze(args.driver, args.plan))
        else:
            report = verify(args) if args.action == "verify" else run(args)
            print(json.dumps(report, indent=2, allow_nan=False))
    except (OSError, KeyError, TypeError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
