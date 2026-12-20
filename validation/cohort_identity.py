## @file cohort_identity.py
# @brief Reconcile the stopped fixed-design campaign against independently pinned inputs and batches.
# @author Watson
"""Read-only verification of the original legacy shards. No trial generation or executable calls."""
import hashlib
import json
from pathlib import Path
import re

if __package__:
    from . import orbital, parity_141560e as parity
else:
    import orbital
    import parity_141560e as parity

## @brief SHA-256 of the original executable that generated all archived counts.
DRIVER = "a44e5005e992f3473b9d3f26d18d44cd682ab545089f9e661ed56b7d6cde6187"
## @brief SHA-256 of the separate arithmetic-only rescore executable.
LIMITS = "9d84e0925b8042c0064f1f5ef31e37c80455eaa46dbc7c2da3416c513c837467"
## @brief Independently pinned evidence index for the sealed 96d61b5 private snapshot.
INVENTORY = "1ce3091a75b0da1afdfe1e33f5b1c71e3b6f5f5e286d76543e42ce889b115c7a"
## @brief Original campaign batch length. Each seed has local counter range [0, count).
BATCH = 20_000_000
## @brief Fixed model, precision, stopping and comparison conventions for this campaign only.
DESIGN = dict(model="96d61b5 orbital SDMC", generator=DRIVER, confidence=.9999,
              interval="central equal-tailed", target=.1, trials="ceil(2000/archive_point)",
              stopping="fixed per case", seed="0x434A4B020000 + (batch << 16) + row",
              counter="[0, count) per seed", precision="max distance to either bound <= 0.1*point",
              contains="archived point inside inclusive interval", overlap="inclusive intervals",
              proportions="adjusted two-sample p > 0.001")


## @brief Verify the declared roster and reference records before any statistical rescoring.
# @param doc Original summary or its limits-only rescore.
# @return Frozen 53-row roster.
def bind(doc):
    expected = parity.roster()
    if (doc.get("driver") != DRIVER or doc.get("limits_driver", LIMITS) != LIMITS or
            doc["confidence"] != DESIGN["confidence"] or doc["target"] != DESIGN["target"]):
        raise ValueError("unexpected campaign driver, limits driver or fixed design")
    if set(doc["planned"]) != {str(n) for n in expected}:
        raise ValueError("incomplete or unexpected plan")
    errors = []
    for n, entry in expected.items():
        key = str(n)
        if doc["planned"][key] != int(entry["planned"]):
            errors.append(f"plan mismatch on row {n}")
        if (key in doc["completed"] and
                parity.reference_hash(doc["completed"][key]["reference"]) != entry["reference"]):
            errors.append(f"reference mismatch on row {n}")
    if errors:
        raise ValueError(", ".join(errors))
    return expected


## @brief Freeze the full set of half-open trial intervals without consulting checkpoints.
# @param expected Independently authenticated worksheet roster.
# @return Mapping of task IDs to mandatory identities and per-row global offsets.
def duties(expected):
    result = {}
    seeds = set()
    for n, row in expected.items():
        total = int(row["planned"])
        for batch, start in enumerate(range(0, total, BATCH)):
            stop = min(total, start+BATCH)
            seed = 0x434A4B020000 + (batch << 16) + n
            if seed in seeds:
                raise ValueError("reused seed in frozen plan")
            seeds.add(seed)
            identity = dict(driver=DRIVER, cdm=row["cdm"], row=n, batch=batch,
                            count=stop-start, seed=seed, confidence=.9999)
            result[(n, batch)] = (identity, start, stop)
    return result


## @brief Check one raw payload against its independently expected task and source.
# @param content Unaltered bytes of the archived JSON checkpoint.
# @param expected Expected identity bound to the batch and half-open interval.
# @param key Independently known message ID from the verified roster.
# @return Parsed worker record.
def decode(content, expected, key):
    doc = json.loads(content, object_pairs_hook=parity.unique)
    identity, output = doc["identity"], doc["output"]
    if (set(doc) != {"identity", "output", "checksum"} or
            json.dumps(identity, sort_keys=True) != json.dumps(expected, sort_keys=True)):
        raise ValueError("checkpoint identity mismatch")
    data = json.dumps([identity, output], sort_keys=True).encode()
    if hashlib.sha256(data).hexdigest() != doc["checksum"]:
        raise ValueError("checkpoint checksum mismatch")
    return orbital.parse(output, key, expected["count"])


## @brief Deduplicate byte-identical retries and recompute interval coverage and aggregate counts.
# @param expected Frozen roster.
# @param submissions Iterable of task ID, raw checkpoint bytes and separately pinned digest.
# @return Per-row coverage. A missing task prevents scoring even when totals look plausible.
def reconcile(expected, submissions):
    tasks = duties(expected)
    seen, invariant = {}, {}
    totals = {n: dict(row=n, hits=0, trials=0, planned=int(r["planned"]), missing=[])
              for n, r in expected.items()}
    for key, raw, pin in submissions:
        if key not in tasks:
            raise ValueError(f"unexpected task {key}")
        digest = hashlib.sha256(raw).hexdigest()
        if digest != pin:
            raise ValueError(f"untrusted checkpoint {key}")
        if key in seen:
            if seen[key] != digest:
                raise ValueError(f"conflicting retry {key}")
            continue
        identity, start, stop = tasks[key]
        n, batch = key
        record = decode(raw, identity, expected[n]["message"])
        fixed = {k: v for k, v in record.items() if k not in ("central", "meets_target", "counts")}
        if invariant.setdefault(n, fixed) != fixed:
            raise ValueError(f"model or sampling window mismatch on row {n}")
        hits, count = record["counts"]
        if count != stop-start or stop > totals[n]["planned"] or start != batch*BATCH:
            raise ValueError(f"trial interval mismatch on row {n}")
        seen[key] = digest
        totals[n]["hits"] += hits
        totals[n]["trials"] += count
    for key, (_, start, stop) in tasks.items():
        if key not in seen:
            totals[key[0]]["missing"].append([start, stop])
    for n, row in totals.items():
        row["complete"] = not row["missing"] and row["trials"] == row["planned"]
        row["window"] = invariant.get(n, {}).get("window")
    return dict(required=len(tasks), saved=len(seen), rows=list(totals.values()))


## @brief Read the sealed archive without trusting the producer's own summary or task index.
# @param root Snapshot root containing SHA256SUMS and C10/precision/stopped.
# @return Independently hashed task submissions.
def archived(root):
    data = (root/"SHA256SUMS").read_bytes()
    if hashlib.sha256(data).hexdigest() != INVENTORY:
        raise ValueError("unrecognized independent checkpoint inventory")
    folder = Path("C10/precision/stopped")
    if hashlib.sha256((root/folder/"conjkit_orbital").read_bytes()).hexdigest() != DRIVER:
        raise ValueError("archived executable mismatch")
    records = {}
    for line in data.decode().splitlines():
        digest, name = line.split(maxsplit=1)
        path = Path(name)
        if path.parent != folder/"results" or not path.name.startswith("row-"):
            continue
        if name != str(path) or path.name in records:
            raise ValueError("invalid or repeated archived checkpoint path")
        records[path.name] = digest
    directory = root/folder/"results"
    if {p.name for p in directory.glob("row-*")} != records.keys():
        raise ValueError("missing or unexpected archived files")
    for name, pin in records.items():
        match = re.fullmatch(r"row-(\d{2})-(\d{5})\.json", name)
        if not match:
            raise ValueError(f"invalid checkpoint name {name}")
        yield tuple(map(int, match.groups())), (directory/name).read_bytes(), pin


## @brief Bind the submitted counts and windows to the disjoint union of authenticated batches.
# @param doc Submitted summary.
# @param root Private evidence root. Reconciliation reads stored files only.
# @return Provenance and exact per-row missing intervals, including the stopped work.
def verify(doc, root):
    expected = bind(doc)
    coverage = reconcile(expected, archived(root))
    for row in coverage["rows"]:
        entry = doc["completed"].get(str(row["row"]))
        if row["complete"] != (entry is not None):
            raise ValueError(f"incorrect completion on row {row['row']}")
        if entry:
            actual = entry["actual"]
            if actual["counts"] != [row["hits"], row["trials"]] or actual["window"] != row["window"]:
                raise ValueError(f"pooled counts or window mismatch on row {row['row']}")
    return dict(design=DESIGN, source=INVENTORY, roster=parity.PIN, **coverage)
