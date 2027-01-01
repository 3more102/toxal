"""Independent bounded capture regression, no GUI dependency."""
import random
import unittest
from toxal_desktop.process_capture import (
    DIAGNOSTIC_LIMIT, MESH_STDOUT_LIMIT, SOLVE_STDOUT_LIMIT, ProcessCapture,
)


class CaptureTests(unittest.TestCase):
    def test_exact_limits_and_independent_streams(self):
        for inspection, stdout in ((False, SOLVE_STDOUT_LIMIT),
                                   (True, MESH_STDOUT_LIMIT)):
            c = ProcessCapture(inspection=inspection)
            block = b"x" * min(1024 * 1024, stdout)
            remaining = stdout
            while remaining:
                n = min(remaining, len(block))
                self.assertTrue(c.append("stdout", block[:n]))
                remaining -= n
            self.assertTrue(c.append("stderr", b"e" * DIAGNOSTIC_LIMIT))
            self.assertEqual(len(c.payload("stdout")), stdout)
            self.assertEqual(len(c.payload("stderr")), DIAGNOSTIC_LIMIT)
            self.assertTrue(c.append("stdout", b""))
            self.assertFalse(c.append("stdout", b"x"))
            self.assertIn(f"{stdout}-byte", c.failure)
            for stream in ("stdout", "stderr"):
                with self.assertRaisesRegex(ValueError, "output limit"):
                    c.payload(stream)

    def test_stderr_overflow_discards_previous_valid_stdout(self):
        c = ProcessCapture()
        self.assertTrue(c.append("stdout", b"prefix"))
        self.assertTrue(c.append("stderr", b"x" * (DIAGNOSTIC_LIMIT - 1)))
        self.assertFalse(c.append("stderr", b"xx"))
        self.assertEqual(c.failure, f"Solver stderr exceeded the {DIAGNOSTIC_LIMIT}-byte output limit.")
        self.assertFalse(c.append("stdout", b"new"))
        for stream in ("stdout", "stderr"):
            with self.assertRaises(ValueError):
                c.payload(stream)

    def test_oversized_chunk_is_not_converted(self):
        class NeverConvert:
            def __len__(self):
                return SOLVE_STDOUT_LIMIT + 1

            def __bytes__(self):
                raise AssertionError("copied oversized data")

        c = ProcessCapture()
        self.assertFalse(c.append("stdout", NeverConvert()))
        self.assertIsNotNone(c.failure)

    def test_random_partition_and_interleaving_reference(self):
        rng = random.Random(837491)
        for trial in range(800):
            c = ProcessCapture()
            # Independently maintain the entire finite sequence. Oracle
            # compares totals against protocol limits, not implementation buffers.
            stdout = bytearray()
            stderr = bytearray()
            failed = False
            for _ in range(rng.randrange(1, 40)):
                stream = rng.choice(("stdout", "stderr"))
                n = rng.choice((0, 1, 15, 127, 4095, 4096, 4097, 8192))
                data = bytes([rng.randrange(256)]) * n
                dest = stdout if stream == "stdout" else stderr
                dest.extend(data)
                failed |= len(stdout) > SOLVE_STDOUT_LIMIT or len(stderr) > DIAGNOSTIC_LIMIT
                self.assertEqual(c.append(stream, data), not failed, (trial, stream, n))
                if not failed:
                    self.assertEqual(c.payload("stdout"), bytes(stdout))
                    self.assertEqual(c.payload("stderr"), bytes(stderr))
            self.assertEqual(c.failure is not None, failed)


if __name__ == "__main__":
    unittest.main(verbosity=2)
