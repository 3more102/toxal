"""Integration checks: a preflight record can never count as an endurance pass."""
import os
import shlex
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from summarize_thermal_m1_runs import summarize


@unittest.skipUnless(sys.platform == "linux", "Linux endurance launcher")
class PreflightTest(unittest.TestCase):
    def test_existing_output_and_preflight_marker(self):
        with tempfile.TemporaryDirectory(prefix="thermal-preflight-") as name:
            root = Path(name)
            out = root / "output"
            archive = root / "unused.a"
            archive.touch()
            launcher = Path(__file__).with_name("run_thermal_m1_endurance.sh")
            env = dict(os.environ, TOXAL_M1_MODE="smoke", TOXAL_M1_TRACE="bounded",
                       TOXAL_M1_PREFLIGHT_ONLY="1", TOXAL_M1_CORE_ARCHIVE=str(archive),
                       CXX=str(root / "compile-must-not-start"))
            for alias in ("TOXAL_M1_SMOKE", "TOXAL_M1_FULL_STEPS", "TOXAL_M1_HALF_STEPS",
                          "TOXAL_M1_DURABLE_DIR"):
                env.pop(alias, None)

            def launch():
                return subprocess.run(
                    ["bash", str(launcher), str(root), str(out)],
                    env=env, capture_output=True, check=False, timeout=20,
                )

            env["TOXAL_M1_PREFLIGHT_ONLY"] = "ambiguous"
            bad = launch()
            self.assertEqual(bad.returncode, 2, bad.stderr)
            self.assertFalse(out.exists())
            env["TOXAL_M1_PREFLIGHT_ONLY"] = "1"
            good = launch()
            self.assertEqual(good.returncode, 0, good.stderr)
            self.assertIn(b"PREFLIGHT_OK_ONLY", good.stdout)
            status = out / "status.txt"
            prior = status.read_bytes()
            r = summarize(out, set())
            self.assertEqual((r["state"], r["fields"], r["solver_seconds"], r["returned"]),
                             ("preflight_only", 0, 0., False))
            self.assertNotEqual(launch().returncode, 0)
            self.assertEqual(prior, status.read_bytes())
            for injected in (b"M1_VERIFICATION_PASS\n", b"phase=build_witness,now\n"):
                status.write_bytes(prior + injected)
                with self.assertRaisesRegex(ValueError, "Invalid preflight-only"):
                    summarize(out, set())
            status.write_bytes(prior)
            (out / "full.progress").touch()
            with self.assertRaisesRegex(ValueError, "Invalid preflight-only"):
                summarize(out, set())

    def test_durable_evidence_capacity_checked_before_launch(self):
        with tempfile.TemporaryDirectory(prefix="thermal-durable-preflight-") as name:
            root = Path(name)
            archive = root / "unused.a"
            archive.touch()
            launcher = Path(__file__).with_name("run_thermal_m1_endurance.sh")
            # Simulate filesystem capacity deterministically without filling a disk.
            probe = root / "probe.py"
            probe.write_text(
                "import os, shutil, sys, types\n"
                "os.stat = lambda path: types.SimpleNamespace("
                "st_dev=1 if path == '.' or os.environ['SHARED'] == '1' else 2)\n"
                "shutil.disk_usage = lambda path: types.SimpleNamespace("
                "free=int(os.environ['RAW' if path == '.' else 'DURABLE']) * 1048576)\n"
                "sys.argv = ['-'] + sys.argv[1:]\n"
                "exec(compile(sys.stdin.read(), '<preflight>', 'exec'))\n",
                encoding="utf-8",
            )
            python = root / "python3"
            python.write_text(
                f'#!/bin/sh\nshift\nexec {shlex.quote(sys.executable)} '
                f'{shlex.quote(str(probe))} "$@"\n',
                encoding="utf-8",
            )
            python.chmod(0o700)
            for raw, durable, shared, expected, error_fragment in (
                (400, 31, 0, 1, b"31 MiB free on the durable evidence volume"),
                (90, 90, 1, 1, b"90 MiB free; need"),
                (400, 32, 0, 0, b""),
                (400, 400, 1, 0, b""),
            ):
                with self.subTest(raw=raw, durable=durable, shared=shared):
                    out = root / f"raw-{raw}-{durable}-{shared}"
                    proof = root / f"proof-{raw}-{durable}-{shared}"
                    env = dict(os.environ, TOXAL_M1_MODE="smoke", TOXAL_M1_TRACE="bounded",
                               TOXAL_M1_PREFLIGHT_ONLY="1", TOXAL_M1_CORE_ARCHIVE=str(archive),
                               TOXAL_M1_DURABLE_DIR=str(proof), PATH=f"{root}:{os.environ['PATH']}",
                               RAW=str(raw), DURABLE=str(durable), SHARED=str(shared),
                               CXX=str(root / "compile-must-not-start"))
                    for alias in ("TOXAL_M1_SMOKE", "TOXAL_M1_FULL_STEPS", "TOXAL_M1_HALF_STEPS"):
                        env.pop(alias, None)
                    r = subprocess.run(
                        ["bash", str(launcher), str(root), str(out)], env=env,
                        capture_output=True, check=False, timeout=20,
                    )
                    self.assertEqual(r.returncode, expected, r.stderr)
                    self.assertIn(error_fragment, r.stderr)
                    status = (proof / "status.txt").read_text()
                    self.assertNotIn("build_witness", status)
                    self.assertEqual("PREFLIGHT_OK_ONLY" in status, expected == 0)
                    self.assertEqual("combined_required_disk_mib=" in status, bool(shared))


if __name__ == "__main__":
    unittest.main()
