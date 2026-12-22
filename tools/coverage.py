#!/usr/bin/env python3
## @file coverage.py
# @brief Run the tests of an instrumented build and report line coverage by directory.
# @author Watson
"""Measure which shipped lines the test suite executes.

Configure and build the coverage preset with Clang, then run this tool on its build
directory. It runs CTest, merges the raw profiles and prints one row per domain. Tests,
examples, validation drivers and dependencies are left out of the report.
"""

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

## @brief Repository root, which prefixes every source file in a profile.
ROOT = Path(__file__).resolve().parents[1]
## @brief Trees whose sources are shipped, each reported as its own row.
DOMAINS = ("apps/case_io", "apps/conjkit", "assessment", "core", "encounter", "io", "probability",
           "screening", "study", "trajectory")
## @brief Path parts that mark a test or a build product inside a domain.
EXCLUDED = ("tests",)


## @brief Find the row a source file belongs to.
# @param name Repository-relative path with forward slashes.
# @return Domain of a shipped source, or None for any other file.
def domain(name):
    parts = name.split("/")
    if any(part in EXCLUDED for part in parts[:-1]):
        return None
    # The longest prefix wins, so a tree inside another could keep a row of its own.
    for candidate in sorted(DOMAINS, key=len, reverse=True):
        if name.startswith(candidate + "/"):
            return candidate
    return None


## @brief Sum covered and total lines of the shipped sources by domain.
# @param document Parsed output of `llvm-cov export -summary-only`.
# @param root Repository root that the file names start with.
# @return Sorted rows of (domain, covered lines, total lines).
def summarize(document, root):
    totals = {}
    for entry in document["data"]:
        for file in entry["files"]:
            try:
                name = Path(file["filename"]).relative_to(root).as_posix()
            except ValueError:
                continue
            row = domain(name)
            if row is None:
                continue
            lines = file["summary"]["lines"]
            done, count = totals.get(row, (0, 0))
            totals[row] = (done + lines["covered"], count + lines["count"])
    return sorted((name, done, count) for name, (done, count) in totals.items())


## @brief Render the rows and their total as a Markdown table.
# @param rows Rows from summarize().
# @return Table text ending with a newline.
def table(rows):
    ## @brief Write a fraction as a percentage with one decimal.
    # @param done Covered lines.
    # @param count Total lines.
    # @return Percentage, or a dash when there is nothing to cover.
    def percent(done, count):
        return f"{100 * done / count:.1f}%" if count else "—"

    out = ["| Directory | Lines covered | Lines | Coverage |", "| --- | ---: | ---: | ---: |"]
    for name, done, count in rows:
        out.append(f"| `{name}` | {done} | {count} | {percent(done, count)} |")
    done, count = sum(r[1] for r in rows), sum(r[2] for r in rows)
    out.append(f"| Total | {done} | {count} | {percent(done, count)} |")
    return "\n".join(out) + "\n"


## @brief Locate an LLVM tool that matches the compiler of the build.
# @param name Tool name without a version suffix, such as llvm-cov.
# @param compiler C++ compiler recorded in the build directory.
# @return Path of the tool.
def tool(name, compiler):
    override = os.environ.get(name.upper().replace("-", "_"))
    if override:
        return override
    # Apple Clang keeps its tools behind xcrun. Other toolchains keep them beside the compiler.
    if sys.platform == "darwin" and compiler.startswith("/usr/bin/"):
        return subprocess.check_output(["xcrun", "-f", name], text=True).strip()
    beside = Path(compiler).resolve().parent
    suffix = Path(compiler).name.partition("clang++")[2]
    for candidate in (beside / (name + suffix), beside / name):
        if candidate.exists():
            return str(candidate)
    found = shutil.which(name + suffix) or shutil.which(name)
    if not found:
        sys.exit(f"cannot find {name}. Set {name.upper().replace('-', '_')} to its path")
    return found


## @brief Read the C++ compiler that configured a build directory.
# @param build Build directory with a CMake cache.
# @return Compiler path.
def compiler_of(build):
    for line in (build / "CMakeCache.txt").read_text(encoding="utf-8").splitlines():
        if line.startswith("CMAKE_CXX_COMPILER:"):
            return line.partition("=")[2]
    sys.exit(f"{build} has no configured C++ compiler")


## @brief List the instrumented programs that the tests of a build run.
# @param build Build directory, where every program is written to the top level.
# @return Executable files, without the test scripts.
def programs(build):
    return sorted(p for p in build.iterdir()
                  if p.is_file() and os.access(p, os.X_OK) and p.suffix == "")


## @brief Run the tests, merge their profiles and write the report.
# @param argv Command line without the program name. Defaults to the process arguments.
# @return Zero when the tests pass and a report is written.
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("build", type=Path, help="build directory of the coverage preset")
    parser.add_argument("--jobs", type=int, default=4, help="tests to run at once")
    options = parser.parse_args(argv)
    build = options.build.resolve()
    work = build / "coverage"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir()
    # One raw profile per process, so tests that run at once do not share a file.
    environment = dict(os.environ, LLVM_PROFILE_FILE=str(work / "%p-%m.profraw"))
    tests = subprocess.run(["ctest", "--test-dir", str(build), "-j", str(options.jobs),
                            "--output-on-failure"], env=environment)
    if tests.returncode:
        return tests.returncode
    compiler = compiler_of(build)
    profile = work / "merged.profdata"
    raw = sorted(str(p) for p in work.glob("*.profraw"))
    if not raw:
        sys.exit("the tests wrote no profile. Build with the coverage preset and Clang")
    subprocess.run([tool("llvm-profdata", compiler), "merge", "-sparse", "-o", str(profile),
                    *raw], check=True)
    objects = programs(build)
    command = [tool("llvm-cov", compiler), "export", "-summary-only",
               f"-instr-profile={profile}", str(objects[0])]
    for other in objects[1:]:
        command += ["-object", str(other)]
    document = json.loads(subprocess.check_output(command, text=True))
    report = table(summarize(document, ROOT))
    (work / "report.md").write_text("## Line coverage of the test suite\n\n" + report,
                                    encoding="utf-8")
    print(report, end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
