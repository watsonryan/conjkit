## @file test_fetch_cara.py
# @brief Fetch a synthetic local repository and check the manifest gate without network access.
# @author Watson
"""Offline tests of the sparse checkout and of the manifest check on fetched fixtures."""

import hashlib
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

if __package__:
    from . import compare, fetch_cara, generate
else:
    import compare
    import fetch_cara
    import generate


## @brief Run Git quietly in one directory with a fixed test identity.
# @param folder Working directory of the command.
# @param args Git arguments.
# @return Standard output without the trailing newline.
def git(folder, *args):
    command = ["git", "-C", str(folder), "-c", "user.name=fixture",
               "-c", "user.email=fixture@example.invalid", *args]
    return subprocess.run(command, check=True, capture_output=True, text=True).stdout.strip()


## @brief Check fetching, sparse checkout and manifest verification against a local repository.
class FetchCara(unittest.TestCase):
    ## @brief Commit 53 synthetic messages, a workbook and one unrelated large directory.
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        ## @brief Parent of the source repository and every output directory.
        self.root = Path(scratch.name)
        ## @brief Local stand-in for the public repository.
        self.source = self.root / "source"
        fixtures = self.source / fetch_cara.FIXTURES
        fixtures.mkdir(parents=True)
        files = {f"case{i:02d}.cdm": f"MESSAGE_ID = case{i:02d}\n".encode() for i in range(53)}
        files[generate.WORKBOOK] = b"synthetic workbook"
        for name, data in files.items():
            (fixtures / name).write_bytes(data)
        (self.source / "DistributedMatlab").mkdir()
        (self.source / "DistributedMatlab/engine.m").write_text("% unrelated source\n")
        git(self.source, "init", "-q")
        git(self.source, "config", "uploadpack.allowFilter", "true")
        git(self.source, "config", "uploadpack.allowAnySHA1InWant", "true")
        git(self.source, "add", "-A")
        git(self.source, "commit", "-q", "-m", "fixtures")
        ## @brief Revision holding the synthetic fixtures.
        self.commit = git(self.source, "rev-parse", "HEAD")
        names = sorted(n for n in files if n.endswith(".cdm")) + [generate.WORKBOOK]
        manifest = "".join(f"{hashlib.sha256(files[n]).hexdigest()}  {n}\n" for n in names)
        ## @brief Manifest digest of the synthetic fixtures, in the form the replay checks.
        self.digest = hashlib.sha256(manifest.encode()).hexdigest()

    ## @brief Fetch into a new directory under the scratch root.
    # @param name Output directory name.
    # @param options Keyword arguments for fetch().
    # @return Verified fixture directory.
    def fetch(self, name="out", **options):
        return fetch_cara.fetch(self.root / name, url=self.source.as_uri(), commit=self.commit,
                                **options)

    ## @brief A matching manifest yields only the fixture directory.
    def test_matching_manifest_returns_fixtures(self):
        with patch.object(compare, "MANIFEST_SHA256", self.digest):
            folder = self.fetch()
        self.assertEqual(folder, self.root / "out" / fetch_cara.FIXTURES)
        self.assertEqual(len(list(folder.glob("*.cdm"))), 53)
        self.assertTrue((folder / generate.WORKBOOK).is_file())
        self.assertFalse((self.root / "out/DistributedMatlab").exists())

    ## @brief A complete checkout also holds the unrelated sources.
    def test_full_checkout_keeps_other_directories(self):
        with patch.object(compare, "MANIFEST_SHA256", self.digest):
            self.fetch(full=True)
        self.assertTrue((self.root / "out/DistributedMatlab/engine.m").is_file())

    ## @brief Fixtures that differ from the recorded manifest are rejected.
    def test_other_manifest_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "expected unmodified PcTestCaseCDMs"):
            self.fetch()

    ## @brief An existing output directory is left untouched.
    def test_existing_output_is_refused(self):
        (self.root / "out").mkdir()
        (self.root / "out/keep.txt").write_text("mine")
        with self.assertRaises(FileExistsError):
            self.fetch()
        self.assertEqual((self.root / "out/keep.txt").read_text(), "mine")

    ## @brief A revision the repository does not hold fails the fetch.
    def test_unknown_revision_fails(self):
        with self.assertRaises(subprocess.CalledProcessError):
            fetch_cara.fetch(self.root / "out", url=self.source.as_uri(), commit="0" * 40)


if __name__ == "__main__":
    unittest.main()
