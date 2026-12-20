## @file plane_reference.py
# @brief Compare native plane kernels with numeric assertions decoded from pinned CARA unit tests.
# @author Watson
"""Read original test inputs from local Git objects. No MATLAB code is executed or distributed."""

import argparse
from decimal import Decimal as D, localcontext
import json
import math
from pathlib import Path
import re
import struct
import subprocess

if __package__:
    from . import compare, generate, plane_inputs
else:
    import compare
    import generate
    import plane_inputs


## @brief Read a file directly from the pinned external Git object database.
# @param root Local Git checkout.
# @param name Repository-relative path.
# @return Exact versioned bytes.
def blob(root, name):
    return plane_inputs.git_bytes(root, "cat-file", "blob", f"{compare.CARA_COMMIT}:{name}")


## @brief Decode the numeric cells in the first sheet of the pinned Alfano BIFF8 files.
# @param raw Bytes of one external TCA workbook.
# @return Numeric cell map keyed by zero-based row and column.
def sheet(raw):
    # The twelve pinned files have a contiguous Workbook stream starting at sector zero.
    # Require that specific layout and sector chain, without accepting arbitrary workbooks.
    if raw[:8] != bytes.fromhex("d0cf11e0a1b11ae1") or raw[30:32] != b"\x09\x00":
        raise ValueError("unexpected TCA container")
    directory = (1+struct.unpack_from("<I", raw, 48)[0])*512
    entry = directory + 128
    if raw[entry:entry+16] != "Workbook".encode("utf-16le"):
        raise ValueError("unexpected workbook directory")
    start, size = struct.unpack_from("<II", raw, entry+116)
    if start != 0 or not 4096 <= size < 16000:
        raise ValueError("unexpected workbook extent")
    sectors = (size+511)//512
    fat = (1+struct.unpack_from("<I", raw, 76)[0])*512
    chain = struct.unpack_from(f"<{sectors}I", raw, fat)
    if chain != (*range(1, sectors), 0xfffffffe):
        raise ValueError("unexpected workbook sector chain")
    data = raw[512:512+size]
    cells = {}
    position = 0
    sheets = 0
    while position < size:
        kind, length = struct.unpack_from("<HH", data, position)
        position += 4
        record = data[position:position+length]
        position += length
        if len(record) != length:
            raise ValueError("truncated BIFF record")
        if kind == 0x809 and struct.unpack_from("<H", record, 2)[0] == 0x10:
            sheets += 1
        if sheets and kind == 0x0a:
            break
        if not sheets or kind not in (0x203, 0x27e, 0xbd):
            continue
        row, first = struct.unpack_from("<HH", record)
        last = struct.unpack_from("<H", record, length-2)[0] if kind == 0xbd else first
        for col in range(first, last+1):
            if kind == 0x203:
                value = struct.unpack_from("<d", record, 6)[0]
            else:
                bits = struct.unpack_from("<i", record, 6+6*(col-first))[0]
                if bits & 2:
                    value = float(bits >> 2)
                else:
                    value = struct.unpack("<d", struct.pack("<Ii", 0, bits & ~3))[0]
                if bits & 1:
                    value /= 100
            if (row, col) in cells or not math.isfinite(value):
                raise ValueError("repeated or invalid BIFF number")
            cells[row, col] = value
    if sheets != 1 or len(cells) != 84:
        raise ValueError("incomplete Alfano sheet")
    return cells


## @brief Extract the two states and their inertial position covariance blocks at TCA.
# @param root Local pinned checkout.
# @param number Published case index.
# @return Two triples of position, velocity and row-major covariance in SI units.
def alfano(root, number):
    base = "DataFiles/AlfanoInputData/Alfano_2009_Test_Cases"
    cells = sheet(blob(root, f"{base}/Case{number} data at TCA.xls"))
    return [([cells[row, i] for i in range(3)], [cells[row+4, i] for i in range(3)],
             [cells[row+8+i, j] for i in range(3) for j in range(3)]) for row in (4, 22)]


## @brief Extract a numeric literal assignment from a pinned test or its parameter block.
# @param text One function or parameter block.
# @param field Exact assignment name.
# @return Flattened values in textual order.
def numbers(text, field):
    value = re.search(r"(?m)^\s*"+field+r"\s*=\s*(\{[^}]*\}|\[[^]]*\][^;]*|[^;\n]+);", text)
    if not value:
        raise ValueError(f"missing numeric field {field}")
    literal, _, scale = value.group(1).partition(".*")
    parts = literal.replace("...", "").translate(str.maketrans(dict.fromkeys("{}[]',;", " ")))
    return [float(x)*float(scale or 1) for x in parts.split()]


## @brief Split literal case data into two ECI positions, velocities and covariances.
# @param text Case body or shared parameters.
# @param count Number of state rows.
# @param index Zero-based row within a vectorized input.
# @param prefix Prefix used by the shared Omitron parameter block.
# @param matrix Covariance field stem.
# @return Two Cartesian triples.
def literals(text, count=1, index=0, prefix="", matrix="cov"):
    pair = []
    for k in "12":
        pos, vel, cov = (numbers(text, prefix+(name.capitalize() if prefix else name)+k)
                         for name in ("r", "v", matrix))
        side = math.isqrt(len(cov)//count)
        if side not in (3, 6) or len(cov) != count*side**2 or len(pos) != 3*count or len(vel) != len(pos):
            raise ValueError("unexpected state or covariance dimensions")
        offset = index*side**2
        pair.append((pos[3*index:3*index+3], vel[3*index:3*index+3],
                     [cov[offset+i*side+j] for i in range(3) for j in range(3)]))
    return pair


## @brief Cartesian vector product using the current decimal context.
# @param x First factor.
# @param y Second factor.
# @return Right-handed vector product.
def cross(x, y):
    return [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]


## @brief Unit direction of a nonzero decimal vector.
# @param vector Three Cartesian components.
# @return Normalized direction.
def unit(vector):
    length = sum(x*x for x in vector).sqrt()
    if not length:
        raise ValueError("undefined direction")
    return [x/length for x in vector]


## @brief Reconstruct inertial position covariances from a unit-test CDM.
# @param root Pinned reference checkout.
# @param name CDM stem.
# @param km Preserve the literal mixed units used in the PcCircle special-case assertions.
# @return Two triples in the units passed to the tested function.
def cdm(root, name, km=False):
    blocks = []
    for line in blob(root, f"DataFiles/SampleCDMs/{name}.cdm").decode("utf-8-sig").splitlines():
        key, sep, value = line.partition("=")
        if not sep:
            continue
        if key.strip() == "OBJECT":
            blocks.append({})
        if blocks:
            blocks[-1][key.strip()] = value.strip()
    if [b["OBJECT"] for b in blocks] != ["OBJECT1", "OBJECT2"]:
        raise ValueError("expected two ordered objects")
    pair = []
    for b in blocks:
        if b["REF_FRAME"] != "EME2000":
            raise ValueError("unsupported CDM frame")
        r = [D.from_float(generate.quantity(b, a, "km", 1 if km else 1000)) for a in "XYZ"]
        v = [D.from_float(generate.quantity(b, a+"_DOT", "km/s", 1 if km else 1000)) for a in "XYZ"]
        x, z = unit(r), unit(cross(r, v))
        axes = (x, cross(z, x), z)
        cov = [[D(0)]*3 for _ in range(3)]
        for i, a in enumerate("RTN"):
            for j, bname in enumerate("RTN"[:i+1]):
                cov[i][j] = cov[j][i] = D.from_float(generate.quantity(b, f"C{a}_{bname}", "m**2"))
        matrix = [sum(axes[i][a]*cov[i][j]*axes[j][c] for i in range(3) for j in range(3))
                  for a in range(3) for c in range(3)]
        pair.append((r, v, matrix))
    return pair


## @brief Project an encounter at the test's stated epoch using high-precision arithmetic.
# @param pair Two triples of position, velocity and inertial position covariance.
# @param radius Combined hard-body radius in the same length unit.
# @return Miss-basis Gaussian and radius, preserving the full supplied separation magnitude.
def project(pair, radius):
    a, b = [[list(map(D, part)) for part in obj] for obj in pair]
    r, v = ([x-y for x, y in zip(a[i], b[i])] for i in (0, 1))
    if not any(r):
        # The probability at a central encounter is independent of the chosen transverse basis.
        r_axis = [D(0)]*3
        r_axis[min(range(3), key=lambda i: abs(v[i]))] = D(1)
    else:
        r_axis = r
    z = unit(cross(r_axis, v))
    x = unit(cross(v, z))
    # The symmetric part of the two supplied covariances defines the quadratic form.
    cov = [(a[2][3*i+j]+a[2][3*j+i]+b[2][3*i+j]+b[2][3*j+i])/2
           for i in range(3) for j in range(3)]
    projected = [sum(u[i]*cov[3*i+j]*w[j] for i in range(3) for j in range(3))
                 for u, w in ((x, x), (x, z), (z, z))]
    return [radius, float(sum(t*t for t in r).sqrt()), 0., *map(float, projected)]


## @brief Read a pinned unit-test source and isolate functions without running MATLAB.
# @param root Pinned Git checkout.
# @param family Source method name.
# @return Shared parameters and method bodies indexed by name.
def source(root, family):
    path = f"DistributedMatlab/ProbabilityOfCollision/UnitTests/{family}_UnitTest.m"
    raw = blob(root, path).decode("utf-8-sig")
    parts = re.split(r"(?m)^\s*function\s+(test\w+)\s*\(", raw)
    return parts[0], dict(zip(parts[1::2], parts[2::2]))


## @brief Resolve a comparison's stored absolute or relative tolerance from the test itself.
# @param body One MATLAB test body.
# @param index Index within a parameterized Alfano series or None for literal examples.
# @param parameters Shared source parameters.
# @return Type and numerical tolerance.
def tolerance(body, index, parameters):
    match = re.search(r"'(RelTol|AbsTol)'\s*,\s*([a-zA-Z0-9.+-]+)", body)
    if not match:
        raise ValueError("missing comparison tolerance")
    mode, token = match.groups()
    if index is not None and token == "AlfanoAccuracy":
        value = numbers(parameters, token)[index]
    elif token == "Accuracy":
        value, = numbers(body, token)
    else:
        value = float(token)
    if not 0 < value < 1:
        raise ValueError("invalid tolerance")
    return mode, value


## @brief Build the numeric assertion inventory, listing excluded nonnumeric and redundant checks.
# @param root Pinned Git database.
# @param suite Requested numeric corpus.
# @return Test records and explicit out-of-scope assertions.
def cases(root, suite):
    if plane_inputs.git_bytes(root, "rev-parse", "--verify", "HEAD").strip().decode() != compare.CARA_COMMIT:
        raise ValueError("checkout does not match pinned CARA commit")
    rows, excluded = [], []
    for family, method in (("PcElrod", "elrod"), ("PcCircle", "principal"), ("Pc2D_Foster", "circle")):
        parameters, tests = source(root, family)
        reference = numbers(parameters, "AlfanoExpSolution")
        radii = numbers(parameters, "AlfanoHBR")
        size = 12 if family == "PcCircle" else 11
        if not (len(reference) == len(radii) == len(numbers(parameters, "AlfanoAccuracy")) == size
                and numbers(parameters, "AlfanoFileNum") == list(range(1, size+1))):
            raise ValueError("incomplete Alfano parameters")
        body = tests.pop("testAlfano")
        for index, (radius, expected) in enumerate(zip(radii, reference)):
            name = f"testAlfano[{index+1}]"
            if family == "PcCircle" and index == 11 and math.isnan(expected):
                excluded.append([family, name, "zero relative velocity, expected NaN"])
                continue
            rows.append((family, name, method, alfano(root, index+1), radius, expected,
                         *tolerance(body, index, parameters)))
        if suite == "alfano":
            continue

        for name, body in tests.items():
            if "verifyEqual(" not in body or name == "testDefaultParameters":
                excluded.append([family, name, "no independent numerical expectation"])
                continue
            if name in ("testZeroMissRelVelVectorized", "testAlfanoVectorized",
                        "testAlfanoVectorizedWithSpecialCases"):
                excluded.append([family, name, "vectorized repetition or runtime reference"])
                continue
            expected = numbers(body, "expSolution")
            tol = tolerance(body, None, parameters)
            kernel = method
            if family == "Pc2D_Foster" and name != "testNonPositiveDefinite":
                kernel = {"testCircularHBR": "circle", "testSquareHBR": "square",
                          "testEqAreaSquareHBR": "equal_area"}[name]
                pairs, radii = [literals(parameters)], numbers(parameters, "OmitronHBR")
            elif family == "PcCircle" and name in ("testOmitronCase1a", "testOmitronCase1b"):
                kernel = "adaptive" if "EstimationMode = 1;" in body else "principal"
                pairs = [literals(parameters, prefix="omitron")]
                radii = numbers(parameters, "omitronHBR")
            elif name == "testMultipleElements":
                pairs, radii = [literals(body, matrix="c")]*len(expected), numbers(body, "HBR")
            elif name == "testZeroMissRelVelSingly":
                pairs = [literals(body)]
                radii = numbers(body, "HBR")
                # The first scalar HBR is followed by a second literal inside the loop.
                special = re.findall(r"(?m)^\s*HBR\s*=\s*([0-9.]+);", body)
                if len(special) != 2:
                    raise ValueError("missing special-case radius")
                for i in range(1, 7):
                    pair = cdm(root, f"AlfanoTestCase{i:02d}", km=True)
                    if i in (2, 4):
                        pair[1] = pair[0][0], pair[1][1], pair[1][2]
                    if i in (3, 5):
                        pair[1] = pair[1][0], pair[0][1], pair[1][2]
                    pairs.append(pair)
                    radii.append(float(special[1]))
            elif "OmitronTestCase_Test07_NonPDCovariance.cdm" in body:
                pairs = [cdm(root, "OmitronTestCase_Test07_NonPDCovariance")]
                radii = numbers(body, "HBR")
            else:
                pairs = [literals(body, len(expected), j) for j in range(len(expected))]
                radii = numbers(body, "HBR")
            if len(expected) != len(radii) or len(expected) != len(pairs):
                raise ValueError(f"incomplete case {family} {name}")
            for i, (pair, radius, value) in enumerate(zip(pairs, radii, expected)):
                label = name if len(pairs) == 1 else f"{name}[{i+1}]"
                if math.isnan(value):
                    excluded.append([family, label, "nonnumeric NaN expectation"])
                else:
                    rows.append((family, label, kernel, pair, radius, value, *tol))
    inventory = [sum(row[0] == k for row in rows)
                 for k in ("PcElrod", "PcCircle", "Pc2D_Foster")]
    if inventory != ([11, 11, 11] if suite == "alfano" else [18, 30, 15]):
        raise ValueError("incomplete numeric assertion inventory")
    return rows, excluded


## @brief Compare the complete ordered output and reject malformed or missing numbers.
# @param rows Numerical assertion records including domain exclusions.
# @param lines Ordered driver output lines.
# @return None. Each requested record gains its numerical or failure evidence.
def parse(rows, lines):
    requested = [row for row in rows if "unsupported" not in row]
    if not requested or len(requested) != len(lines):
        raise ValueError("incomplete native response")
    for i, (row, line) in enumerate(zip(requested, lines), 1):
        fields = line.split()
        if len(fields) != 3 or fields[:2] != [str(i), row["kernel"]]:
            raise ValueError("unexpected response order or method")
        if re.fullmatch(r"error\.[0-7]", fields[2]):
            row.update(failure=fields[2], passed=False)
            continue
        value = float(fields[2])
        if not 0 <= value <= 1:
            raise ValueError("invalid probability")
        target = row["expected"]
        error = abs(D.from_float(value)-D.from_float(target))
        limit = D.from_float(row["tolerance"])
        if row["comparison"] == "RelTol":
            limit *= D.from_float(abs(target))
        row.update(actual=value, absolute_error=float(error), passed=error <= limit)
        if target:
            row["relative_error"] = float(error / D.from_float(abs(target)))


## @brief Evaluate the six regular PcCircle radius examples by miss-axis conditional integration.
# @param projected Miss-axis mean and covariance plus the combined radius.
# @return Independently estimated disk mass and the relative step-halving change.
def conditional(projected):
    radius, x, y, xx, xy, yy = projected
    if not (radius > 0 and y == 0 and yy > 0):
        raise ValueError("unsupported conditional reference domain")
    # Condition X on Y without diagonalizing the covariance. The transformed
    # chord y = radius sin(theta) removes the square-root endpoint singularity.
    slope = xy/yy
    sigma = math.sqrt(D(xx)-D(xy)**2/D(yy))
    scale = math.sqrt(2)*sigma

    ## @brief Evaluate the probability density times the transformed chord width.
    # @param theta Chord angle between negative and positive pi/2.
    # @return Integrand with respect to angle.
    def density(theta):
        transverse = radius*math.sin(theta)
        half = radius*math.cos(theta)
        mean = abs(x+slope*transverse)
        mass = (math.erfc((mean-half)/scale)-math.erfc((mean+half)/scale))/2
        return half*mass*math.exp(-.5*transverse**2/yy)/math.sqrt(2*math.pi*yy)

    values = []
    for n in (16384, 32768):
        values.append(math.pi/n*math.fsum(density((i/n-.5)*math.pi) for i in range(1, n)))
    if not all(0 < p < 1 for p in values) or abs(values[0]/values[1]-1) > 1e-12:
        raise ValueError("unresolved radius-sweep reference")
    return values[1], abs(values[0]/values[1]-1)


## @brief Evaluate the projected kernels on the external test assertions.
# @param root Local pinned Git checkout.
# @param driver Compiled conjkit_plane_reference.
# @param suite Selected test collection.
# @return JSON-compatible case and summary evidence.
def audit(root, driver, suite):
    rows, batch = [], []
    with localcontext() as context:
        context.prec = 80
        records, excluded = cases(root, suite)
        for family, label, kernel, pair, radius, target, mode, tolerance_value in records:
            if not 0 <= target <= 1:
                raise ValueError("invalid reference probability")
            row = dict(family=family, case=label, kernel=kernel, expected=target,
                       comparison=mode, tolerance=tolerance_value)
            rows.append(row)
            if radius <= 0 or not math.isfinite(radius):
                row.update(unsupported="outside finite positive native HBR domain", passed=False)
                continue
            projected = project(pair, radius)
            if not all(math.isfinite(x) for x in projected):
                raise ValueError("nonfinite projection")
            if label.startswith("testMultipleElements["):
                estimate, change = conditional(projected)
                row.update(independent=estimate, refinement=change)
            batch.append(f"{len(batch)+1} {kernel} " + " ".join(map(repr, projected)))
        result = subprocess.run([str(driver.resolve())], input="\n".join(batch)+"\n",
                                text=True, capture_output=True, timeout=120, check=True)
        parse(rows, result.stdout.splitlines())
        for row in rows:
            if "independent" in row and "actual" in row:
                ref = row["independent"]
                row["native_relative_to_independent"] = abs(row["actual"]/ref-1)
                row["archive_relative_to_independent"] = abs(row["expected"]/ref-1)
    summary = {}
    for name in ("PcElrod", "PcCircle", "Pc2D_Foster"):
        data = [item for item in rows if item["family"] == name]
        summary[name] = dict(total=len(data), passed=sum(r["passed"] for r in data),
                             unsupported=sum("unsupported" in r for r in data),
                             errors=sum("failure" in r for r in data))
    return dict(commit=compare.CARA_COMMIT, suite=suite, summary=summary, rows=rows,
                scope="Numeric kernel outputs only. No MATLAB execution, warning or flag replay.",
                projection="Full stated miss length and supplied-epoch covariance in miss axes.",
                special_units="PcCircle CDM special cases retain the input's mixed numerical units.",
                excluded=excluded)


## @brief Compare a pinned external unit-test collection without importing source or binary fixtures.
# @return Zero only if every selected numerical assertion is present and passes.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("driver", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--suite", choices=("alfano", "all"), default="all")
    args = parser.parse_args()
    report = audit(args.root, args.driver, args.suite)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(json.dumps(report["summary"], indent=2))
    return int(any(not row["passed"] for row in report["rows"]))


if __name__ == "__main__":
    raise SystemExit(main())
