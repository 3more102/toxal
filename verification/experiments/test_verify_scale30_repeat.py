"""Exercise the repeat-check CLI with synthetic ledgers, not a real scale result."""
import csv
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from check_thermal_m1_progress import HEADER, MEMORY_HEADER


SCRIPT = Path(__file__).with_name("verify_scale30_repeat.py")


class ScaleRepeatTest(unittest.TestCase):
    def synthetic_run(self, folder, defect):
        def write(name, rows):
            with (folder / name).open("w", newline="") as stream:
                csv.writer(stream).writerows(rows)

        (folder / "status.txt").write_text(
            "SCALE_PROBE_MULTI_STEP_PASS\nsteps=4\ncells=30081024\n"
            "capacity=dynamic\ncap_mib=7800\nearly_release=1\nexit_code=0\n"
        )
        # Only the logical size is needed for rejected audit cases. These
        # synthetic zero bytes must never match the archived field hashes.
        with (folder / "scale.trace").open("wb") as trace:
            trace.truncate(5 * 129 * 129 * 307 * 8)
        progress, ledger, memory = [HEADER], [], [MEMORY_HEADER]
        for i in range(5):
            time = .25 + i * .125
            progress.append(["field", i, time, i, 0, 0])
            memory.append([i, 1, 2, 1, 2])
            if i:
                wall = -.125*.125*(40+20*(time-.0625))
                ledger.append([time, 0, 0, 0, -wall, wall, 0, 1, 0, 2, wall])
        progress.append(["return", 4, .75, 5, 0, 0])
        if defect == "clock":
            progress[-1][3] = 1
        elif defect == "field":
            progress[-2][4] = "nan"
        elif defect == "balance":
            ledger[-1][6] = 10
        elif defect == "peak":
            memory[-2][3] = 2
        write("scale.progress", progress)
        write("scale.ledger", ledger)
        write("scale.memory", memory)

    def test_rejects_invalid_evidence_before_computing_prefix_hashes(self):
        for defect, message in (
            ("clock", "Invalid solver or physical time"),
            ("field", "Nonfinite progress"),
            ("balance", "Accepted ledger misses heat-balance/wall gate"),
            ("peak", "Memory high-water mark fell"),
        ):
            with self.subTest(defect=defect), TemporaryDirectory() as temp:
                folder = Path(temp)
                self.synthetic_run(folder, defect)
                result = subprocess.run([sys.executable, "-B", str(SCRIPT), temp],
                                        capture_output=True, text=True, check=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)
                self.assertEqual(result.stdout, "")


if __name__ == "__main__":
    unittest.main()
