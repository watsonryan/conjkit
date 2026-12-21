#!/usr/bin/env python3
## @file test_inventory.py
# @brief Generate the published list of tests from the tests a build registers.
# @author Watson
"""Print docs/test_inventory.md for a build configured with the CLI preset.

The list holds test names and labels only, so it is the same on every platform. Counts in
the guides refer to this file instead of being typed by hand.
"""

import json
import subprocess
import sys

## @brief Label of the tests that run the command-line executable.
PROCESS = "cli"
## @brief Labels that group tests by kind. Every other label is a review case ID.
GROUPS = frozenset({PROCESS, "review_regression", "study"})
## @brief Tests that exist only with local, optional inputs.
OPTIONAL = frozenset({"conjkit.io.corpus"})


## @brief Read the name and labels of every test registered in one build directory.
# @param build Configured build directory.
# @param ctest CTest executable.
# @return Pairs of test name and label list.
def registered(build, ctest="ctest"):
    listing = subprocess.run([ctest, "--show-only=json-v1"], cwd=build, check=True,
                             capture_output=True, text=True)
    tests = []
    for test in json.loads(listing.stdout)["tests"]:
        labels = next((p["value"] for p in test.get("properties", []) if p["name"] == "LABELS"),
                      [])
        tests.append((test["name"], labels))
    return tests


## @brief Format one table of tests in name order.
# @param tests Pairs of test name and label list.
# @return Markdown table rows with a header.
def table(tests):
    rows = ["| Test | Labels |", "| --- | --- |"]
    rows += [f"| `{name}` | {', '.join(sorted(labels)) or '—'} |" for name, labels in sorted(tests)]
    return "\n".join(rows)


## @brief Write the inventory document for a set of registered tests.
# @param tests Pairs of test name and label list.
# @return Complete Markdown text ending with a newline.
def render(tests):
    tests = [(name, labels) for name, labels in tests if name not in OPTIONAL]
    process = [t for t in tests if PROCESS in t[1]]
    library = [t for t in tests if PROCESS not in t[1]]
    cases = sorted((label, name) for name, labels in tests for label in labels
                   if label not in GROUPS)

    ## @brief Count with a singular or plural noun.
    # @param count Number of items.
    # @param noun Singular noun phrase.
    # @return Count followed by the matching form.
    def number(count, noun):
        return f"{count} {noun}" if count == 1 else f"{count} {noun}s"

    return "\n".join([
        "<!--",
        "@file test_inventory.md",
        "@brief Tests registered by the CLI preset, generated from the build.",
        "@author Watson",
        "Regenerate with python3 -B tools/test_inventory.py build/presets/cli > "
        "docs/test_inventory.md",
        "-->",
        "",
        "# Test inventory",
        "",
        f"The CLI preset registers {number(len(tests), 'test')}: "
        f"{number(len(library), 'library test')} and {number(len(process), 'process test')}.",
        "The release and validation presets register the library tests alone.",
        "`cli.test_inventory` fails when this file differs from the build.",
        "",
        "## Library tests",
        "",
        table(library),
        "",
        "## Process tests",
        "",
        "These run the command-line executable.",
        "",
        table(process),
        "",
        "## Review case labels",
        "",
        "Select a test by the acceptance case it reproduces with `ctest -L`.",
        "",
        "| Case ID | Test |",
        "| --- | --- |",
        *[f"| `{label}` | `{name}` |" for label, name in cases],
        "",
    ])


## @brief Generate the inventory text for one build directory.
# @param build Build directory configured with the CLI preset.
# @param ctest CTest executable.
# @return Complete Markdown text.
def generate(build, ctest="ctest"):
    return render(registered(build, ctest))


## @brief Print the inventory for the build directory named on the command line.
# @return Zero after printing, two for a missing argument.
def main():
    if len(sys.argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    sys.stdout.write(generate(sys.argv[1]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
