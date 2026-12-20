## @file portable.py
# @brief Score independent Gaussian reference cases and compare the same sweep across builds.
# @author Watson
"""Recompute portable numerical evidence using only the Python standard library."""

import argparse
from decimal import Decimal as D, localcontext
import itertools
import json
from pathlib import Path
import platform
import subprocess
import sys

if __package__:
    from . import moments, planes, precision
else:
    import moments
    import planes
    import precision

## @brief Relative limits for disk mass and finite-window mean inward crossings.
TOLERANCE = {"disk": D("1e-12"), "entries": D("1e-8")}


## @brief Generate axis-aligned SI cases before invoking either native kernel.
# @return Pairs of driver requests and optional required rejection codes.
def cases():
    # Speed, inter-object correlation, variance ratio, miss, radius, half-path length.
    for speed, rho, ratio in itertools.product((.125, 1, 512, 16384),
                                                (-.75, 0, .75, .984375), (1, 64, 2**20, 2**33)):
        yield ("disk", speed, rho, ratio, .125, .03125, 0), None
    for miss, radius in itertools.product((0, .5, 4, 12, 24, 36), (2**-16, .03125, .125)):
        yield ("disk", 1, 0, 4, miss, radius, 0), None
    for speed, rho, distance in itertools.product((.125, 128, 16384), (-.75, 0, .75), (.5, 2)):
        yield ("entries", speed, rho, 1, 0, 1, distance), None
    yield ("disk", .0625, 0, 1, 0, 1, 0), "encounter.slow_encounter"
    yield ("disk", 1, 1, 1, 0, 1, 0), "encounter.bad_joint_covariance"
    yield ("disk", 1, 0, 2**34, 0, .125, 0), "pc.ill_conditioned"
    yield ("disk", 1, 0, 1, 40, .03125, 0), "pc.numerical_range"


## @brief Evaluate twice the standard normal CDF minus one by integrating its density series.
# @param x Signed argument with absolute value at most six.
# @return Signed probability between minus one and one.
def centered(x):
    if abs(x) > 6:
        raise ValueError("outside the finite-window reference domain")
    term = total = x
    for k in range(1, 300):
        term *= -x*x / (2*k)
        total += term / (2*k+1)
        if abs(term) < D("1e-75"):
            return total * (2 / planes.PI).sqrt()
    raise ArithmeticError("normal series did not converge")


## @brief Integrate first entry over the independent Gaussian transverse radius.
# @param radius Physical sphere radius in meters.
# @param distance Distance from the mean at closest approach to either endpoint in meters.
# @param variance Common position variance in square meters.
# @return Expected inward entries for a straight pass with deterministic velocity.
def entries(radius, distance, variance):
    with localcontext() as ctx:
        ctx.prec = 100
        r, length = radius / variance.sqrt(), distance / variance.sqrt()
        if min(r, length) <= 0:
            raise ValueError("positive finite window and radius required")
        boundary = (centered(length-r) + centered(length+r)) / 2
        phi = (-length**2 / 2).exp() / (2 * planes.PI).sqrt()
        correction = phi * ((length*r).exp() + (-length*r).exp() - 2) / length
        result = boundary + (-r*r / 2).exp() * (correction - centered(length))
        ctx.prec = 55
        return +result


## @brief Compute the reference directly from pair parameters without native projected data.
# @param request Method and six exact binary inputs.
# @return Decimal mass or expected count.
def reference(request):
    method, _, rho, ratio, miss, radius, distance = request
    variance = 1 - D(rho)
    if method == "entries":
        return entries(D(radius), D(distance), variance)
    return moments.disk(D(0), D(miss), D(ratio) * variance, D(0), variance, D(radius))


## @brief Require complete ordered output and preserve each numerical or rejection failure.
# @param output Native executable output, one numbered line per case.
# @return Scored rows in roster order.
def score(output):
    roster = list(cases())
    lines = output.splitlines()
    if len(lines) != len(roster):
        raise ValueError("incomplete sweep")
    rows = []
    for i, ((request, rejected), line) in enumerate(zip(roster, lines), 1):
        index, raw = line.split()
        if index != str(i):
            raise ValueError("missing or misordered case")
        row = dict(id=i, request=request, actual=raw, passed=False)
        if rejected:
            row.update(expected=rejected, passed=raw == rejected, group="rejection")
        else:
            expected = reference(request)
            row.update(expected=str(expected), group=request[0])
            if not raw.startswith(("pc.", "rates.", "encounter.")):
                error = precision.relative(D.from_float(float(raw)), expected)
                row.update(relative=str(error), passed=error <= TOLERANCE[request[0]])
        rows.append(row)
    return rows


## @brief Summarize every evaluated method and acceptance limit.
# @param plane Eight-region synthetic comparison from the independent projection tool.
# @param rows Scored sweep, including expected rejections.
# @return Generated outcome totals and maximum observed relative errors.
def summary(plane, rows):
    result = {name: dict(passed=stats["passed"], total=plane["total"], worst=stats["worst"],
                         tolerance=str(plane["tolerance"]))
              for name, stats in plane["summary"].items()}
    for group in (*TOLERANCE, "rejection"):
        subset = [r for r in rows if r["group"] == group]
        errors = [D(r["relative"]) for r in subset if "relative" in r]
        result["sweep_" + group] = dict(
            passed=sum(r["passed"] for r in subset), total=len(subset),
            worst=str(max(errors)) if errors else None,
            tolerance=str(TOLERANCE[group]) if group in TOLERANCE else None)
    return result


## @brief Separate the choice of physical region from the error in integrating that region.
# @param plane Recorded reference values for each projected pair.
# @return Markdown table of the observed square versus disk differences and inclusive decisions.
def regions(plane):
    cuts = tuple(map(D, ("1e-8", "1e-7", "1e-6", "1e-4")))
    lines = ["", "## Effect of replacing the disk with a square", "",
             "Each percentage is 100 × (square mass / disk mass − 1) using independent references.",
             "Decision changes count inclusive comparisons at 10⁻⁸, 10⁻⁷, 10⁻⁶ and 10⁻⁴.",
             "These differences measure a change in region and do not affect the integration score.",
             "", "| Region | Minimum (case) | Maximum (case) | Decision changes |",
             "| --- | ---: | ---: | ---: |"]
    for j, name in enumerate(plane["methods"]):
        if "square" not in name and "equal_area" not in name:
            continue
        delta, changes = [], 0
        for row in plane["rows"]:
            disk, square = D(row["reference"][0]), D(row["reference"][j])
            delta.append((100 * (square / disk - 1), row["row"]))
            changes += sum((square >= cut) != (disk >= cut) for cut in cuts)
        lo, hi = min(delta), max(delta)
        lines.append(f"| {name} | {lo[0]:+.4f}% ({lo[1]}) | {hi[0]:+.4f}% ({hi[1]}) | "
                     f"{changes}/{len(delta)*len(cuts)} |")
    return lines


## @brief Create a summary from the same record that controls the command exit code.
# @param report Evidence and build identity.
# @return Markdown table with explicit limits and any failing rows.
def markdown(report):
    lines = [f"# Conjkit {report['version']} numerical checks", "",
             f"{report['compiler']} on {report['system']} {report['machine']}", "",
             "The first eight rows use independently projected synthetic RTN encounters.",
             "The sweep uses fixed inertial axes. Entries are finite-window expected counts.",
             "The checks exclude the archived workbook and the stopped Monte Carlo study.", "",
             "| Method | Passed | Relative limit | Maximum relative error |",
             "| --- | ---: | ---: | ---: |"]
    for name, item in report["summary"].items():
        worst = f"{D(item['worst']):.5E}" if item["worst"] else "—"
        lines.append(f"| {name} | {item['passed']}/{item['total']} | "
                     f"{item['tolerance'] or 'exact status'} | {worst} |")
    lines.extend(regions(report["plane"]))
    for row in report["sweep"]:
        if not row["passed"]:
            lines.append(f"\nCase {row['id']} returned {row['actual']}, expected {row['expected']}.")
    return "\n".join(lines) + "\n"


## @brief Recompute all regional errors from the recorded values and check the full roster.
# @param plane Decoded eight-region report, including every reference and native value.
# @return True only for 128 ordered rows and eight complete, passing method summaries.
def valid_plane(plane):
    n, methods = 128, list(planes.NAMES)
    if (plane.get("methods") != methods or plane.get("total") != n
            or plane.get("tolerance") != float(TOLERANCE["disk"])
            or len(plane.get("rows", [])) != n):
        return False
    worst = {name: D(0) for name in methods}
    for i, row in enumerate(plane["rows"]):
        if (row.get("row") != i or row.get("key") != f"synthetic-{i}"
                or any(len(row.get(k, [])) != len(methods)
                       for k in ("actual", "reference", "relative"))):
            return False
        for j, name in enumerate(methods):
            error = precision.relative(D(row["actual"][j]), D(row["reference"][j]))
            if error > TOLERANCE["disk"] or str(error) != row["relative"][j]:
                return False
            worst[name] = max(worst[name], error)
    return plane.get("summary") == {
        name: dict(passed=n, worst=str(worst[name])) for name in methods}


## @brief Compare all build pairs on identical fixed inputs with the original error limits.
# @param paths Independent JSON reports produced by this command.
# @return True when both the per-build checks and all pairwise comparisons pass.
def compare_builds(paths):
    if len(paths) < 2 or len({path.resolve() for path in paths}) != len(paths):
        raise ValueError("provide at least two distinct reports")
    reports = []
    for path in paths:
        report = json.loads(path.read_text())
        if not valid_plane(report.get("plane", {})):
            raise ValueError(f"incomplete or failed regional evidence {path}")
        identity = ("compiler", "machine", "system", "version")
        if any(all(prev[key] == report[key] for key in identity) for prev in reports):
            raise ValueError(f"duplicate build identity {path}")
        rows = report["sweep"]
        raw = "".join(f"{row['id']} {row['actual']}\n" for row in rows)
        rescored = score(raw)
        if (json.loads(json.dumps(rescored)) != rows or not all(r["passed"] for r in rescored)
                or report.get("summary") != summary(report["plane"], rescored)):
            raise ValueError(f"failed or inconsistent report {path}")
        reports.append(report)
    maxima = {name: D(0) for name in TOLERANCE}
    print("## Fixed sweep across builds", end="\n\n")
    print("| Build A | Build B | Quantity | Cases | Maximum relative spread | Case |")
    print("| --- | --- | --- | ---: | ---: | ---: |")
    for a, b in itertools.combinations(reports, 2):
        if a["version"] != b["version"]:
            raise ValueError("different Conjkit versions")
        for name in TOLERANCE:
            errors = [(abs(D(float(x["actual"])) - D(float(y["actual"]))) / D(x["expected"]), x["id"])
                      for x, y in zip(a["sweep"], b["sweep"]) if x["group"] == name]
            worst, case = max(errors)
            maxima[name] = max(maxima[name], worst)
            spread = f"{worst:.5E}" if worst else "0"
            print(f"| {a['system']} {a['compiler']} {a['machine']} | "
                  f"{b['system']} {b['compiler']} {b['machine']} | {name} | {len(errors)} | "
                  f"{spread} | {case if worst else '—'} |")
    for name, worst in maxima.items():
        print(f"\nMaximum relative spread for {name} across {len(reports)} builds "
              f"was {worst:.5E} (limit {TOLERANCE[name]}).")
    return all(worst <= TOLERANCE[name] for name, worst in maxima.items())


## @brief Run one portable audit or compare independently generated audit records.
# @return Nonzero for an incomplete inventory or failed numerical check.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path, nargs="+")
    parser.add_argument("--sweep", type=Path)
    parser.add_argument("--planes", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--compiler")
    parser.add_argument("--version")
    args = parser.parse_args()
    if args.compare:
        return int(not compare_builds(args.compare))
    if not all((args.sweep, args.planes, args.output, args.compiler, args.version)):
        parser.error("supply the two drivers, output directory, compiler and package version")
    requests = "".join(" ".join(map(str, case)) + "\n" for case, _ in cases())
    run = subprocess.run([str(args.sweep.resolve())], input=requests, capture_output=True,
                         text=True, check=True, timeout=120)
    rows = score(run.stdout)
    plane = planes.audit(args.planes, planes.synthetic())
    machine = subprocess.check_output([str(args.sweep.resolve()), "--machine"], text=True).strip()
    report = dict(compiler=args.compiler, version=args.version, machine=machine,
                  system=platform.system(), python=sys.version.split()[0], sweep=rows, plane=plane,
                  summary=summary(plane, rows))
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    table = markdown(report)
    (args.output / "report.md").write_text(table, encoding="utf-8")
    print(table)
    return int(any(s["passed"] != s["total"] for s in report["summary"].values()))


if __name__ == "__main__":
    raise SystemExit(main())
