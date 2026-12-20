## @file test_plane_inputs.py
# @brief Verify a synthetic Git tree and inspect the exact plane capture records.
# @author Watson
"""Offline handoff, source verification and binary interchange tests."""

import contextlib
import hashlib
import io
import os
from pathlib import Path
import struct
import subprocess
import tempfile
import unittest
from unittest.mock import patch

if __package__:
    from . import compare, generate, plane_inputs
else:
    import compare
    import generate
    import plane_inputs


## @brief Build two distinct SI-convertible states with signed zero and RTN correlations.
# @param row Worksheet number encoded in the primary's X position and the shared radius.
# @return Synthetic KVN bytes for the narrow fixture decoder.
def message(row):
    fields = [f"MESSAGE_ID = case{row}", f"COMMENT HBR = {row}.25 [m]"]
    for role, state, block in [
        (1, (row, "-0", -3, 4, -5, 6), (100, -2, 300, 4, -5, 600)),
        (2, (7, -8, 9, -10, 11, -12), (700, 8, 900, -10, 11, 1200)),
    ]:
        fields.extend([f"OBJECT = OBJECT{role}", "REF_FRAME = EME2000"])
        for axis, x, v in zip("XYZ", state[:3], state[3:]):
            fields.extend([f"{axis} = {x} [km]", f"{axis}_DOT = {v} [km/s]"])
        keys = ("CR_R", "CT_R", "CT_T", "CN_R", "CN_T", "CN_N")
        fields.extend(f"{k} = {x} [m**2]" for k, x in zip(keys, block))
    return "\n".join(fields).encode()


## @brief Run the full verifier in an isolated checkout without a remote or external inputs.
class PlaneInputs(unittest.TestCase):
    ## @brief Execute a local Git operation inside the private synthetic checkout.
    # @param args Git subcommand followed by its arguments.
    # @return Trimmed standard output.
    def git(self, *args):
        return subprocess.check_output(["git", "-C", self.root, *args], text=True).strip()

    ## @brief Create a temporary Git tree, 53 test messages and independent test pins.
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        ## @brief Temporary handoff with the replay index and fixture hashes.
        self.handoff = Path(temp.name)
        ## @brief Synthetic source and data checkout.
        self.root = self.handoff / "checkout"
        self.root.mkdir()
        ## @brief Fresh binary destination for this invocation.
        self.output = self.handoff / "plane.bin"
        env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
        env.update(GIT_CONFIG_NOSYSTEM="1", GIT_CONFIG_GLOBAL=os.devnull, GIT_ALLOW_PROTOCOL="")
        isolated = patch.dict(os.environ, env, clear=True)
        isolated.start()
        self.addCleanup(isolated.stop)
        self.git("init", "--quiet", "--template=")
        ## @brief Expected ten function paths with synthetic, distinguishable contents.
        self.sources = []
        for directory, names in [
            ("ProbabilityOfCollision", "PcCircle"),
            ("ProbabilityOfCollision/Utils",
             "CheckAndResizeCov CheckAndResizePosVel FindNearbyCA Product3x3 eig2x2"),
            ("Utils/AugmentedMath", "GenGCQuad cov_make_symmetric erf_vec_dif"),
            ("Utils/CovarianceTransformations", "RIC2ECI"),
        ]:
            for name in names.split():
                path = self.root / "DistributedMatlab" / directory / (name + ".m")
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(f"% Synthetic {name}\n".encode())
                self.sources.append(path)
        self.git("add", "DistributedMatlab")
        # A tagged tree supports the same object:path lookup without creating commits.
        tree = self.git("write-tree")
        self.git("update-ref", "refs/tags/fixture", tree)
        self.git("symbolic-ref", "HEAD", "refs/tags/fixture")

        ## @brief Local originals verified against the synthetic manifest.
        self.fixtures = self.root / "DataFiles/PcTestCaseCDMs"
        self.fixtures.mkdir(parents=True)
        (self.fixtures / generate.WORKBOOK).write_bytes(b"synthetic workbook")
        ## @brief Reverse-ordered index to detect reliance on input iteration order.
        self.index = self.handoff / "experiments/evidence/replay.csv"
        ## @brief Digests of the synthetic workbook and all source messages.
        self.manifest = self.handoff / "experiments/replay/fixtures.sha256"
        for path in (self.index, self.manifest):
            path.parent.mkdir(parents=True)
        with self.index.open("w") as index:
            index.write("id,sheet_row,target\n")
            for row in range(54, 1, -1):
                index.write(f"case{row},{row},Pc2D\n")
                (self.fixtures / f"case{row}.cdm").write_bytes(message(row))
        with self.manifest.open("w") as manifest:
            for path in sorted(self.fixtures.iterdir()):
                manifest.write(f"{compare.digest(path.read_bytes())}  {path.name}\n")
        pins = patch.multiple(compare, CARA_COMMIT=tree,
                              REPLAY_SHA256=compare.digest(self.index.read_bytes()),
                              MANIFEST_SHA256=compare.digest(self.manifest.read_bytes()))
        pins.start()
        self.addCleanup(pins.stop)

    ## @brief Capture the tool's digest and diagnostics without starting a separate interpreter.
    # @return Process status, standard output and standard error.
    def invoke(self):
        output, errors = io.StringIO(), io.StringIO()
        args = list(map(str, (self.handoff, self.root, self.output)))
        with contextlib.redirect_stdout(output), contextlib.redirect_stderr(errors):
            code = plane_inputs.main(args)
        return code, output.getvalue(), errors.getvalue()

    ## @brief Check every field, row order, little-endian encoding and the sign of zero.
    def test_layout(self):
        status, digest, errors = self.invoke()
        self.assertEqual((status, errors), (0, ""))
        payload = self.output.read_bytes()
        self.assertEqual(len(payload), 53 * 26 * 8)
        self.assertEqual(digest, hashlib.sha256(payload).hexdigest() + "\n")
        for i, values in enumerate(struct.iter_unpack("<26d", payload), start=2):
            self.assertEqual(values, (i, i + .25, i * 1000, -0., -3000, 4000, -5000, 6000,
                                      100, -2, 300, 4, -5, 600,
                                      7000, -8000, 9000, -10000, 11000, -12000,
                                      700, 8, 900, -10, 11, 1200))
            offset = ((i - 2) * 26 + 3) * 8
            self.assertEqual(struct.unpack_from("<Q", payload, offset)[0], 1 << 63)

    ## @brief A checkout at a different revision fails before reading individual blobs.
    def test_wrong_revision(self):
        with patch.object(compare, "CARA_COMMIT", "0" * len(compare.CARA_COMMIT)):
            status, digest, errors = self.invoke()
        self.assertEqual((status, digest), (2, ""))
        self.assertIn("pinned commit", errors)
        self.assertFalse(self.output.exists())

    ## @brief An unavailable checkout object cannot authorize capture from working files alone.
    def test_missing_revision(self):
        self.git("symbolic-ref", "HEAD", "refs/heads/absent")
        status, digest, errors = self.invoke()
        self.assertEqual((status, digest), (3, ""))
        self.assertIn("HEAD", errors)
        self.assertFalse(self.output.exists())

    ## @brief Even changing only line endings invalidates any of the ten source files.
    def test_modified_source(self):
        for path in self.sources:
            with self.subTest(source=path.name):
                original = path.read_bytes()
                path.write_bytes(original.replace(b"\n", b"\r\n"))
                status, digest, errors = self.invoke()
                self.assertEqual((status, digest), (2, ""))
                self.assertIn(path.stem, errors)
                self.assertFalse(self.output.exists())
                path.write_bytes(original)

    ## @brief Local replacement objects must never redefine the source pin.
    def test_replaced_blob(self):
        source = self.sources[0]
        original = self.git("hash-object", str(source))
        source.write_bytes(b"% replacement\n")
        changed = self.git("hash-object", "-w", str(source))
        self.git("update-ref", f"refs/replace/{original}", changed)
        self.assertEqual(self.git("cat-file", "blob", original), "% replacement")
        self.assertEqual(self.invoke()[:2], (2, ""))
        self.assertFalse(self.output.exists())

    ## @brief Reject altered originals, handoff hashes and worksheet mappings before writing.
    def test_altered_data(self):
        for path in (self.index, self.manifest, self.fixtures / generate.WORKBOOK,
                     self.fixtures / "case34.cdm"):
            with self.subTest(file=path.name):
                original = path.read_bytes()
                path.write_bytes(original + b" ")
                self.assertEqual(self.invoke()[:2], (2, ""))
                self.assertFalse(self.output.exists())
                path.write_bytes(original)

    ## @brief Unavailable files are distinct from changed bytes.
    def test_missing_input(self):
        for path in (self.fixtures / "case12.cdm", self.sources[0]):
            with self.subTest(file=path.name):
                original = path.read_bytes()
                path.unlink()
                self.assertEqual(self.invoke()[:2], (3, ""))
                self.assertFalse(self.output.exists())
                path.write_bytes(original)

    ## @brief Preserve any existing output exactly and suppress the success digest.
    def test_existing_output(self):
        self.output.write_bytes(b"previous capture")
        self.assertEqual(self.invoke()[:2], (2, ""))
        self.assertEqual(self.output.read_bytes(), b"previous capture")


if __name__ == "__main__":
    unittest.main()
