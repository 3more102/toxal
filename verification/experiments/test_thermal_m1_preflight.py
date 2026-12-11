"""Integration checks: a preflight record can never count as an endurance pass."""
import os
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


if __name__ == "__main__":
    unittest.main()
