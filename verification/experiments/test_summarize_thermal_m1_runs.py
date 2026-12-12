import contextlib
import csv
import io
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from check_thermal_m1_progress import HEADER, MEMORY_HEADER
from summarize_thermal_m1_runs import GATES, main, summarize
from thermal_m1_trace_evidence import HEADER as FRAME_HEADER


class SummaryTest(unittest.TestCase):
    def fixture(self, root, *, mode="half-hour", seconds=1801, committed=12,
                returned=True, marker=True, profile="frontier"):
        root.mkdir()
        planned = 12
        frame = (129 * 129 * 209 if profile == "frontier" else 65 * 65 * 33) * 8
        t0 = "2026-12-08T06:00:00Z"
        gate, key = GATES[mode]
        lines = [f"mode={mode}", f"profile={profile}", "steps=12", "cap_mib=6500",
                 f"started={t0}", "trace_mode=bounded", f"minimum_solver_seconds={gate}"]
        if marker:
            lines.extend([f"phase=complete,{t0}", key])
        (root / "status.txt").write_text("\n".join(lines) + "\n")
        def wr(name, rows):
            with (root / name).open("w", newline="") as f:
                csv.writer(f).writerows(rows)
        progress, ledger, memory, hashes = [HEADER], [], [MEMORY_HEADER], [FRAME_HEADER]
        for i in range(committed + 1):
            t = .25 + i * .125
            progress.append(["field", i, t, seconds*i/planned, 0, 0])
            memory.append([i, 1, 2, 1, 2])
            hashes.append([i, frame, "0"*64])
            if i:
                wall = -.125*.125*(40+20*(t-.0625))
                ledger.append([t, 0, 0, 0, -wall, wall, 0, 1, 0, 2, wall])
        if returned:
            progress.append(["return", committed, .25 + committed * .125, seconds, 0, 0])
        for name, rows in [("full.progress", progress), ("full.ledger", ledger),
                           ("full.memory", memory), ("full.frames.csv", hashes)]:
            wr(name, rows)

    def test_distinct_success_classes(self):
        with TemporaryDirectory() as d:
            for mode, (threshold, _) in GATES.items():
                p = Path(d) / mode
                self.fixture(p, mode=mode, seconds=threshold)
                self.assertEqual(summarize(p, set())["state"], "pass")

    def test_missing_return_short_clock_or_wrong_marker_never_passes(self):
        with TemporaryDirectory() as d:
            for i, options in enumerate([dict(returned=False), dict(seconds=1799),
                                          dict(mode="full", seconds=1801), dict(committed=11)]):
                p = Path(d) / str(i)
                self.fixture(p, **options)
                with self.assertRaises(ValueError):
                    summarize(p, set())

    def test_endurance_marker_requires_the_frontier_mesh(self):
        with TemporaryDirectory() as d:
            for mode, (threshold, _) in GATES.items():
                p = Path(d) / mode
                self.fixture(p, mode=mode, seconds=threshold, profile="wide")
                with self.subTest(mode=mode), self.assertRaisesRegex(ValueError, "frontier"):
                    summarize(p, set())

    def test_conflicting_status_keys_do_not_override_run_identity(self):
        with TemporaryDirectory() as d:
            p = Path(d) / "ambiguous"
            self.fixture(p)
            status = p / "status.txt"
            status.write_text("profile=wide\n" + status.read_text())
            with self.assertRaisesRegex(ValueError, "Duplicate status key: profile"):
                summarize(p, set())

    def test_prefix_only_can_be_active_or_interrupted(self):
        with TemporaryDirectory() as d:
            p = Path(d) / "prefix"
            self.fixture(p, marker=False, committed=3, returned=False)
            self.assertEqual(summarize(p, set())["state"], "interrupted")
            self.assertEqual(summarize(p, {p.resolve()})["state"], "active")
            self.assertEqual(summarize(p, set())["accepted_steps"], 3)

    def test_copy_not_counted_twice(self):
        with TemporaryDirectory() as d:
            a, b = (Path(d) / n for n in ("a", "b"))
            self.fixture(a)
            self.fixture(b)
            out = io.StringIO()
            with patch("sys.argv", ["rollup", str(a), str(b)]), contextlib.redirect_stdout(out):
                self.assertEqual(main(), 1)
            self.assertIn('"half-hour": 1', out.getvalue())
            self.assertIn("invalid_evidence", out.getvalue())


if __name__ == "__main__":
    unittest.main()
