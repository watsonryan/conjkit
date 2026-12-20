## @file cohort.py
# @brief Run and resume independent, predeclared orbital Monte Carlo batches.
# @author Watson
"""Size all studies before sampling and save completed batches for a verified local restart."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess

if __package__:
    from . import compare, orbital
else:
    import compare
    import orbital


## @brief Divide a fixed sample into distinct counter streams, including a final partial batch.
# @param row Sheet row from 2 through 54.
# @param trials Total fixed sample size.
# @param size Trials per full batch.
# @return Ordered triples of ordinal, count and stream key.
def batches(row, trials, size=20000000):
    if not (2 <= row <= 54 and 0 < trials < 2**35 and 0 < size <= 20000000):
        raise ValueError("invalid cohort plan")
    return [(i, min(size, trials-start), 0x434A4B020000 + (i << 16) + row)
            for i, start in enumerate(range(0, trials, size))]


## @brief Replace a local checkpoint only after all bytes have been written.
# @param path Target in the local study directory.
# @param value JSON-compatible record.
def save(path, value):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    tmp.replace(path)


## @brief Bind the raw output to the executable, CDM, row and sample plan.
# @param identity Immutable batch inputs.
# @param output Unmodified driver record.
# @return Checksum of the canonical input and output pair.
def checksum(identity, output):
    return compare.digest(json.dumps([identity, output], sort_keys=True).encode())


## @brief Execute or revalidate one complete independent batch.
# @param driver Absolute path of the native orbital worker.
# @param version Digest of the frozen executable.
# @param directory Study checkpoint directory.
# @param row Worksheet row.
# @param key Original CDM identifier.
# @param data Verified provider bytes.
# @param task Ordinal, count and key.
# @return Task identity and decoded record, including zero hits.
def block(driver, version, directory, row, key, data, task):
    i, count, seed = task
    path = directory/f"row-{row:02d}-{i:05d}.json"
    expected = dict(driver=version, cdm=compare.digest(data), row=row, batch=i,
                    count=count, seed=seed, confidence=.9999)
    if path.exists():
        record = json.loads(path.read_bytes())
        text = record["output"]
        if record["identity"] != expected or record["checksum"] != checksum(expected, text):
            raise ValueError(f"stale or damaged batch {path.name}")
        return task, orbital.parse(text, key, count)
    if compare.digest(driver.read_bytes()) != version:
        raise ValueError("driver changed during study")
    job = subprocess.run([str(driver), str(count), str(seed)], input=data, capture_output=True,
                         timeout=max(1800, count/1000))
    if job.returncode:
        raise RuntimeError(f"row {row} batch {i} driver exit {job.returncode} {job.stderr!r}")
    text = job.stdout.decode()
    actual = orbital.parse(text, key, count)
    save(path, dict(identity=expected, output=text, checksum=checksum(expected, text)))
    return task, actual


## @brief Pool only disjoint complete studies of the same physical encounter and window.
# @param driver Native exact interval calculator.
# @param tasks Full plan in ascending batch order.
# @param blocks Completed batch records in arbitrary order.
# @return Combined observations with equal-tailed limits on the total counts.
def pool(driver, tasks, blocks):
    ordered = sorted(blocks, key=lambda item: item[0])
    if not tasks or [task for task, _ in ordered] != tasks:
        raise ValueError("incomplete or duplicate cohort")
    if len({task[2] for task in tasks}) != len(tasks):
        raise ValueError("reused seed")
    common = None
    hits = trials = 0
    for (_, count, _), result in ordered:
        row = {k: v for k, v in result.items() if k not in ("counts", "central", "meets_target")}
        if (common is not None and row != common) or count != result["counts"][1]:
            raise ValueError("different encounters, windows or plans")
        common = row
        hits += result["counts"][0]
        trials += count
    limits = subprocess.check_output([str(driver), "--limits", str(hits), str(trials)])
    lo, hi = map(float, limits.split())
    p = hits/trials
    if not 0 <= lo <= p <= hi <= 1:
        raise ValueError("invalid aggregate interval")
    return dict(common, counts=[hits, trials], central=[lo, hi],
                meets_target=p > 0 and max(p-lo, hi-p) <= .1*p)


## @brief Execute a predeclared cohort with a restartable directory of independent batches.
# @param args Verified inputs, target executable, work controls and checkpoint location.
# @return True if all planned statistical checks passed, false on any incomplete result.
def study(args):
    driver = args.driver.resolve()
    version = compare.digest(driver.read_bytes())
    directory = args.directory
    directory.mkdir(exist_ok=True, parents=True)
    cases, digests, refs = orbital.inputs(args)
    sizes, deferred = orbital.precision_design(refs, args.precision_cap)
    groups = {n: batches(n, sizes[n]) for n in sorted(sizes, key=sizes.get)}
    results = {n: [] for n in groups}
    completed, errors = {}, {}
    report = dict(driver=version, planned=sizes, deferred=deferred,
                  trials=sum(sizes.values()), confidence=.9999, target=.1,
                  completed=completed, errors=errors, passed=False)
    with ThreadPoolExecutor(max_workers=args.workers) as workers:
        futures = {}
        for n, tasks in groups.items():
            key = cases[n][0]
            name = key+".cdm"
            data = compare.reference_bytes(args.fixtures/name, digests[name])
            for task in tasks:
                future = workers.submit(block, driver, version, directory, n, key, data, task)
                futures[future] = n, task
        for future in as_completed(futures):
            n, task = futures[future]
            try:
                results[n].append(future.result())
                if len(results[n]) < len(groups[n]):
                    continue
                if compare.digest(driver.read_bytes()) != version:
                    raise ValueError("driver changed during study")
                actual = pool(driver, groups[n], results[n])
                actual["p_value"] = orbital.proportions(actual["counts"], refs[n]["counts"])
                scores = orbital.score(actual, refs[n])
                checks = {k: scores[k] for k in ("contains", "overlap", "precision", "proportions")}
                completed[n] = dict(actual=actual, reference=refs[n], passed=checks)
                print("row", n, actual["counts"], checks, flush=True)
            except (OSError, KeyError, RuntimeError, ValueError, subprocess.SubprocessError) as exc:
                errors[f"{n}-{task[0]}"] = str(exc)
                print("failure", n, task, str(exc), flush=True)
            save(directory/"summary.json", report)
    report["passed"] = (len(completed) == len(sizes) and not errors and not deferred and
                        all(all(x["passed"].values()) for x in completed.values()))
    save(directory/"summary.json", report)
    return report["passed"]


## @brief Run all 53 studies by default, with a smaller explicit budget for local testing.
# @return Nonzero for unresolved, deferred or statistically discordant cases.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("driver", "handoff", "fixtures", "directory"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--precision-cap", type=int, default=2**35-1)
    args = parser.parse_args()
    if not 1 <= args.workers <= 64:
        parser.error("invalid worker count")
    return int(not study(args))


if __name__ == "__main__":
    raise SystemExit(main())
