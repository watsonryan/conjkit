## @file cohort_audit.py
# @brief Audit a fixed Monte Carlo summary independently without dispatching trials.
# @author Watson
"""Check the 53-case plan, original decisions and native limits. Keep diagnostics separate."""
import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path

if __package__:
    from . import cohort_identity
else:
    import cohort_identity


## @brief Compute both inclusive binomial tails by summing relative weights from zero hits.
# @param x Observed hit count.
# @param n Fixed sample size.
# @param p Decimal success probability.
# @return Decimal probabilities of at most and at least x hits.
def binomial(x, n, p):
    if p == 1:
        return Decimal(x == n), Decimal(1)
    if not 0 <= p < 1 or not 0 <= x <= n or max(x, n*p) > 100000:
        raise ValueError("outside small-count study range")
    with localcontext() as ctx:
        ctx.prec = 85
        odds = p/(1-p)
        left, mass = Decimal(0), Decimal(1)
        for i in range(x):
            left += mass
            mass = mass * (n-i) * odds / (i+1)
        center = right = mass
        for i in range(x, n):
            mass = mass * (n-i) * odds / (i+1)
            if right + mass == right:
                break  # Successive weight ratios decrease, so all later terms are smaller.
            right += mass
        return (left+center)/(left+right), right/(left+right)


## @brief Sum hypergeometric weights by splitting adjacent integer ratios into a balanced tree.
# @param n First sample size.
# @param m Second sample size.
# @param k Combined successes.
# @param lo First included success count.
# @param hi Exclusive end of counts.
# @param x Observed count after orienting the table toward the mode.
# @param stop First count past the mode with mass at most the observed mass, or end of support.
# @return Numerator and denominator of the interval's weight ratio and the scaled total and tail sums.
def weights(n, m, k, lo, hi, x, stop):
    if hi-lo == 1:
        # The ratio of consecutive masses equals a/b. Scale the initial unit weight by b.
        a = (n-lo)*(k-lo)
        b = (lo+1)*(m-k+lo+1)
        return a, b, b, 0 if x < lo < stop else b
    mid = (lo+hi)//2
    a, b, total, tails = weights(n, m, k, lo, mid, x, stop)
    c, d, rest, other = weights(n, m, k, mid, hi, x, stop)
    # Right subtree weights are relative to the mass at mid, a/b times the mass at lo.
    return a*c, b*d, total*d+a*rest, tails*d+a*other


## @brief Compute Fisher's two-sided conditional probability using exact integer mass ordering.
# @param x Native hits.
# @param n Native trials.
# @param y Archived hits.
# @param m Archived trials.
# @return Exact fraction of conditional mass no more likely than the observed table, including ties.
def fisher(x, n, y, m):
    if y*(n-x) <= (x+1)*(m-y+1):
        x, n, y, m = y, m, x, n
    k = x+y
    lo, hi = max(0, k-m), min(n, k)
    # The ratios decrease monotonically. Only the open interval (x, stop) has greater mass.
    a = b = 1
    stop = hi+1
    for i in range(x, hi):
        a *= (n-i)*(k-i)
        b *= (i+1)*(m-k+i+1)
        if a <= b:
            stop = i+1
            break
    _, _, total, tails = weights(n, m, k, lo, hi+1, x, stop)
    return Fraction(tails, total)


## @brief Independently check a completed comparison using only its pooled counts and limits.
# @param row Worksheet row.
# @param planned Required fixed native draw count.
# @param record Native and archived summary plus the original four checks.
# @return Recomputed decisions, endpoint bracket failures and separate sensitivity diagnostics.
def review(row, planned, record):
    actual, ref = record["actual"], record["reference"]
    x, n = actual["counts"]
    y, m = ref["counts"]
    if (any(type(v) is not int for v in (x, n, y, m)) or not 0 <= x <= n == planned
            or not 0 < y <= m < 2**35 or x+y > 100000):
        raise ValueError(f"invalid or unsupported counts on row {row}")
    lo, hi = actual["central"]
    point, lower, upper = ref["sample"]
    values = (lo, hi, point, lower, upper, actual["p_value"])
    if (any(type(v) not in (float, int) or not 0 <= v <= 1 for v in values)
            or not lo <= x/n <= hi or not lower <= point <= upper
            or point != y/m or n != math.ceil(2000/point)):
        raise ValueError(f"inconsistent estimates, limits or plan on row {row}")

    # Check the outward binary64 bracket, not just proximity to a rounded confidence limit.
    cut = Decimal(1-(1+.9999)/2)
    mismatches = []
    for label, bound, side in (("lower", lo, 1), ("upper", hi, 0)):
        if (side and x == 0) or (not side and x == n):
            continue  # The preceding range check fixes these endpoints at zero and one.
        tail = binomial(x, n, Decimal(bound))[side]
        inward = binomial(x, n, Decimal(math.nextafter(bound, x/n)))[side]
        if not tail <= cut < inward:
            mismatches.append(label)

    # Invert the fixed-point test directly and recompute the adjusted z statistic with fractions.
    with localcontext() as ctx:
        ctx.prec = 85
        left, right = binomial(x, n, Decimal(y)/m)
    p, q = Fraction(x+1, n+2), Fraction(y+1, m+2)
    variance = p*(1-p)/(n+2) + q*(1-q)/(m+2)
    adjusted = math.erfc(math.sqrt(float((p-q)**2/(2*variance))))
    pc = Fraction(x, n)
    checks = dict(contains=min(left, right) >= cut, overlap=hi >= lower and lo <= upper,
                  precision=x > 0 and max(pc-Fraction(lo), Fraction(hi)-pc) <= pc/10,
                  proportions=adjusted > .001)
    if (checks != record["passed"] or any(type(v) is not bool for v in record["passed"].values())
            or checks["contains"] != (lo <= point <= hi)
            or checks["precision"] is not actual["meets_target"]
            or checks["proportions"] != (actual["p_value"] > .001)):
        raise ValueError(f"inconsistent original decisions on row {row}")
    conditional = fisher(x, n, y, m)
    return dict(row=row, native=[x, n], central=[lo, hi], archived=[y, m], checks=checks,
                endpoint_mismatches=mismatches, adjusted_p=adjusted,
                fixed_lower_tail=float(left), fixed_upper_tail=float(right),
                conditional_p=float(conditional), conditional_bonferroni_53=float(min(1, 53*conditional)))


## @brief Reject repeated JSON keys before a later row could silently overwrite an earlier one.
# @param pairs Key-value pairs in the input.
# @return Unique mapping.
def unique(pairs):
    fields = dict(pairs)
    if len(fields) != len(pairs):
        raise ValueError("duplicate summary key")
    return fields


## @brief Audit an uncapped cohort summary, preserving every failed and missing case.
# @param raw Summary bytes from cohort.py or a rescore of the same draws.
# @param archive Optional private snapshot root, required for authenticated shard accounting.
# @return Original campaign status and separate independent statistics.
def audit(raw, archive=None):
    doc = json.loads(raw, object_pairs_hook=unique)
    coverage = None
    if archive is not None:
        coverage = cohort_identity.verify(doc, archive)
    elif doc.get("driver") == cohort_identity.DRIVER:
        cohort_identity.bind(doc)
    planned, completed = doc["planned"], doc["completed"]
    if (doc["confidence"] != .9999 or doc["target"] != .1 or doc["errors"] != {}
            or doc["deferred"] != {} or set(planned) != {str(i) for i in range(2, 55)}
            or any(type(v) is not int or not 2000 <= v < 2**35 for v in planned.values())
            or doc["trials"] != sum(planned.values()) or not completed.keys() <= planned.keys()):
        raise ValueError("expected the full 53-case fixed design with no worker errors")
    rows = [review(int(key), planned[key], completed[key]) for key in sorted(completed, key=int)]
    unscored = sorted(map(int, planned.keys()-completed.keys()))
    failed = [r["row"] for r in rows if not all(r["checks"].values())]
    mismatches = [[r["row"], name] for r in rows for name in r["endpoint_mismatches"]]
    passed = not failed and not unscored
    if doc["passed"] is not passed:
        raise ValueError("incorrect campaign status")
    return dict(source_sha256=hashlib.sha256(raw).hexdigest(), passed=doc["passed"],
                scope="authenticated_shards" if coverage else "arithmetic_only",
                coverage=coverage, verified_complete=bool(coverage and not unscored),
                study_passed=(passed and not mismatches) if coverage else None,
                passed_count=len(rows)-len(failed), failed=failed, unscored=unscored,
                endpoint_mismatches=mismatches, rows=rows,
                caveat="Conditional tests assume fixed margins. Archive-dependent sizing and "
                       "stopping limit interpretation. No diagnostic changes the original checks.")


## @brief Read a summary and emit JSON without starting any simulations.
# @return Zero for a verified pass, one for any discrepancy, two for invalid input, three for arithmetic alone.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path)
    parser.add_argument("--archive", type=Path, help="sealed 96d61b5 evidence root")
    args = parser.parse_args()
    try:
        result = audit(args.summary.read_bytes(), args.archive)
    except (OSError, ArithmeticError, KeyError, AttributeError, TypeError, ValueError) as error:
        parser.error(str(error))
    print(json.dumps(result, indent=2, allow_nan=False))
    if not result["passed"] or result["endpoint_mismatches"]:
        return 1
    return 0 if result["study_passed"] else 3


if __name__ == "__main__":
    raise SystemExit(main())
