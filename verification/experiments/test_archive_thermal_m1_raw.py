"""Guarded archive transfer rejects unproven or modified evidence."""
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from archive_thermal_m1_raw import ARTIFACTS, archive_run, file_hash
import test_summarize_thermal_m1_runs as summary_tests


class ArchiveTest(unittest.TestCase):
    def fixture(self, root):
        proof, raw = (root / x for x in ("proof", "raw"))
        summary_tests.SummaryTest().fixture(proof)
        raw.mkdir()
        for i, name in enumerate(ARTIFACTS):
            (raw/name).write_bytes(bytes(range(128))*(i+1))
        (proof/"raw-location.txt").write_text(f"raw_directory={raw}\n")
        (proof/"final-artifacts.sha256").write_text(
            "".join(f"{file_hash(raw/name)}  {name}\n" for name in ARTIFACTS))
        return proof, raw

    def test_release_preserves_exact_archive_contents(self):
        with TemporaryDirectory() as temp:
            root = Path(temp).resolve()
            proof, raw = self.fixture(root)
            expected = {name: (raw/name).read_bytes() for name in ARTIFACTS}
            archive = root/"archive.tar.zst"
            archive_run(proof, raw, archive, release=True)
            self.assertTrue(archive.is_file())
            self.assertTrue(all(not (raw/name).exists() for name in ARTIFACTS))
            subprocess.run(["tar", "--zstd", "-xf", str(archive), "-C", str(raw)], check=True)
            self.assertEqual(expected, {name: (raw/name).read_bytes() for name in ARTIFACTS})

    def test_completion_without_release_keeps_raw(self):
        with TemporaryDirectory() as temp:
            root = Path(temp).resolve()
            proof, raw = self.fixture(root)
            archive_run(proof, raw, root/"copy.tar.zst")
            self.assertTrue(all((raw/name).exists() for name in ARTIFACTS))

    def test_modified_or_missing_file_not_released(self):
        with TemporaryDirectory() as temp:
            root = Path(temp).resolve()
            proof, raw = self.fixture(root)
            (raw/"resume.trace").write_bytes(b"wrong file")
            with self.assertRaisesRegex(ValueError, "integrity"):
                archive_run(proof, raw, root/"copy.tar.zst", release=True)
            self.assertTrue((raw/"resume.trace").exists())
            self.assertFalse((root/"copy.tar.zst").exists())

    def test_unproven_or_wrong_location_not_archived(self):
        with TemporaryDirectory() as temp:
            root = Path(temp).resolve()
            proof, raw = self.fixture(root)
            with self.assertRaisesRegex(ValueError, "does not match"):
                archive_run(proof, root, root/"copy.tar.zst", release=True)
            status = (proof/"status.txt").read_text().replace("HALF_HOUR_VERIFICATION_PASS", "")
            (proof/"status.txt").write_text(status)
            with self.assertRaisesRegex(ValueError, "completed"):
                archive_run(proof, raw, root/"copy.tar.zst", release=True)
            self.assertTrue((raw/"state.chk").exists())


if __name__ == "__main__":
    unittest.main()
