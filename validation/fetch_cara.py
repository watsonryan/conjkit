#!/usr/bin/env python3
## @file fetch_cara.py
# @brief Fetch the pinned public CARA test messages and verify them against the recorded manifest.
# @author Watson
"""Check out the 53 public test messages and workbook at the pinned CARA revision.

The default fetches only the fixture directory. Use --full for a complete checkout, which the
Octave and MATLAB comparisons need. Requires Git and network access to the public repository.
"""

import argparse
from pathlib import Path
import subprocess
import sys

if __package__:
    from . import cdm_cli, compare
else:
    import cdm_cli
    import compare

## @brief Public repository that publishes the reference messages and workbook.
URL = "https://github.com/nasa/CARA_Analysis_Tools"
## @brief Directory of the 53 test messages and the workbook within that repository.
FIXTURES = "DataFiles/PcTestCaseCDMs"


## @brief Check out one revision into a new directory and verify the fixture manifest.
# @param out New directory for the checkout.
# @param url Repository to fetch from.
# @param commit Full revision to check out.
# @param full Check out every file instead of the fixture directory alone.
# @return Verified fixture directory inside the checkout.
def fetch(out, url=URL, commit=compare.CARA_COMMIT, full=False):
    out = Path(out)
    if out.exists():
        raise FileExistsError(f"{out} already exists")

    ## @brief Run Git in the checkout and stop on the first failure.
    # @param args Git arguments.
    def git(*args):
        subprocess.run(["git", "-C", str(out), "-c", "advice.detachedHead=false", *args],
                       check=True, capture_output=True, text=True)

    out.mkdir(parents=True)
    git("init", "-q")
    git("remote", "add", "origin", url)
    if not full:
        git("sparse-checkout", "set", FIXTURES)
    # Fetch the commit and trees first. The checkout then requests only the files it needs.
    git("fetch", "-q", "--depth", "1", "--filter=blob:none", "origin", commit)
    git("checkout", "-q", "FETCH_HEAD")
    folder = out / FIXTURES
    cdm_cli.messages(folder)
    return folder


## @brief Fetch the pinned revision from the command line and print the fixture directory.
# @param argv Argument tokens, or None for the process arguments.
# @return Zero after a verified checkout, one for a failed fetch or a manifest mismatch.
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--out", type=Path, required=True, help="new checkout directory")
    parser.add_argument("--full", action="store_true", help="check out every file")
    options = parser.parse_args(argv)
    try:
        folder = fetch(options.out, full=options.full)
    except subprocess.CalledProcessError as error:
        print(f"git failed: {error.stderr.strip()}", file=sys.stderr)
        return 1
    except (FileExistsError, ValueError) as error:
        print(error, file=sys.stderr)
        return 1
    print(folder)
    return 0


if __name__ == "__main__":
    sys.exit(main())
