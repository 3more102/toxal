"""Tests for the bounded endurance proof and its failure cases."""
import csv
import hashlib
import io
import unittest

from check_thermal_m1_progress import HEADER, inspect_progress
from thermal_m1_trace_evidence import audit, capture


class EvidenceTest(unittest.TestCase):
    data = b"aaaaBBBBccccDDDD"
    steps, split, size = 3, 2, 4

    def evidence(self):
        manifest, suffix = io.StringIO(), io.BytesIO()
        capture(io.BytesIO(self.data), manifest, suffix, self.size, self.steps, self.split)
        return manifest.getvalue(), suffix.getvalue()

    def read(self, manifest, suffix):
        return audit(csv.reader(io.StringIO(manifest)), io.BytesIO(suffix),
                     self.size, self.steps, self.split)

    def test_every_frame_digest_and_exact_retained_suffix(self):
        manifest, suffix = self.evidence()
        rows = list(csv.reader(io.StringIO(manifest)))[1:]
        self.assertEqual([r[2] for r in rows], [
            hashlib.sha256(self.data[i:i+4]).hexdigest() for i in range(0, len(self.data), 4)])
        self.assertEqual(suffix, self.data[8:])
        self.assertEqual(self.read(manifest, suffix), len(self.data))

    def test_capture_rejects_partial_or_extra_frame(self):
        for broken in [self.data[:-1], self.data + b"X", b""]:
            with self.subTest(broken=broken), self.assertRaises(ValueError):
                capture(io.BytesIO(broken), io.StringIO(), io.BytesIO(), self.size, self.steps, self.split)

    def test_audit_rejects_modified_short_or_extra_suffix(self):
        manifest, suffix = self.evidence()
        for broken in [b"?" + suffix[1:], suffix[:-1], suffix+b"\x00"]:
            with self.subTest(broken=broken), self.assertRaises(ValueError):
                self.read(manifest, broken)

    def test_audit_rejects_missing_duplicate_or_bad_manifest(self):
        manifest, suffix = self.evidence()
        lines = manifest.splitlines(keepends=True)
        for broken in ["".join(lines[:-1]), manifest+lines[-1],
                       manifest.replace("1,4,", "0,4,"),
                       manifest.replace("2,4,", "2,5,"),
                       manifest.replace("0,4,", "0,4,!")]:
            with self.subTest(broken=broken), self.assertRaises(ValueError):
                self.read(broken, suffix)

    def test_bounded_trace_still_requires_solver_return_and_duration(self):
        manifest, suffix = self.evidence()
        total = self.read(manifest, suffix)
        progress = [HEADER, *[
            ["field", str(i), str(.25+.125*i), str(i), "0", "0"]
            for i in range(self.steps+1)]]
        returned = progress + [["return", "3", ".625", "4", "0", "0"]]
        self.assertEqual(inspect_progress(iter(returned), total, self.size, steps=3, minimum=0),
                         (4, 4., True))
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            inspect_progress(iter(progress), total, self.size, steps=3, minimum=0)
        with self.assertRaisesRegex(ValueError, "only|Only"):
            inspect_progress(iter(returned), total, self.size, steps=3, minimum=3600)


if __name__ == "__main__":
    unittest.main()
