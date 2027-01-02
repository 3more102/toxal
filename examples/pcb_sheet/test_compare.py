"""Run python3 -B examples/pcb_sheet/test_compare.py [path/to/toxal-pcb]."""

import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import compare

HERE = Path(__file__).resolve().parent
CLI = Path(sys.argv.pop(1)).resolve() if len(sys.argv) == 2 else None


def fixture():
    return dict(nx=2, ny=2, width_m=.04, height_m=.02, ambient_C=20,
                component_W=.1, joule_W=0, balance_W=0, cg_iterations=1,
                temperature_C=[21, 22, 23, 24], coupled_residual_W=[0])


class Comparison(unittest.TestCase):
    def test_reject_invalid_data(self):
        for key, bad in (
            ("nx", True), ("ny", 2.0), ("nx", 0), ("ny", 257),
            ("width_m", float("inf")), ("ambient_C", -1),
            ("temperature_C", [20] * 3), ("temperature_C", [float("nan")] * 4),
            ("temperature_C", [20, 21, 22, 301]), ("temperature_C", [20, 21, 22, 4]),
            ("component_W", -1), ("joule_W", False), ("balance_W", 1e-6),
            ("cg_iterations", 1.5), ("coupled_residual_W", []),
            ("coupled_residual_W", [1e-3]), ("coupled_residual_W", [-1, 0]),
        ):
            with self.subTest(key=key, bad=bad), self.assertRaises(ValueError):
                compare.validate({**fixture(), key: bad})
        with self.assertRaises(ValueError):
            compare.validate({})

    def test_duplicate_and_oversize(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp, "source.json")
            path.write_text('{"nx":1,"nx":2}')
            with self.assertRaisesRegex(ValueError, "duplicate"):
                compare.load(path)
            path.write_bytes(b" " * 4_194_305)
            with self.assertRaisesRegex(ValueError, "exceeds"):
                compare.load(path)

    def test_mismatched_mesh(self):
        a = fixture()
        for changes in (dict(nx=1, ny=4), dict(height_m=.03), dict(width_m=.08)):
            with self.assertRaisesRegex(ValueError, "mesh"):
                compare.compare(a, {**a, **changes})

    def test_no_script_injection(self):
        a = compare.validate(dict(fixture(), metadata="</script><iframe>"))
        page = compare.report(a, a, [("<iframe>.json", "abcd")])
        self.assertNotIn("<iframe>", page)
        self.assertIn("&lt;iframe&gt;.json", page)
        self.assertNotIn("@@NUMBERS@@", page)

    def test_cell_order_units_and_delta(self):
        a = fixture()
        b = dict(a, temperature_C=[23, 22, 27, 20])
        arrays = a["temperature_C"], b["temperature_C"], compare.compare(a, b)
        table, vtk = io.StringIO(), io.StringIO()
        compare.write_csv(table, a, arrays)
        compare.write_vtk(vtk, a, arrays)
        rows = list(csv.DictReader(io.StringIO(table.getvalue())))
        self.assertEqual([float(r["candidate_minus_baseline_K"]) for r in rows], [2, 0, 4, -4])
        self.assertEqual([float(r["x_m"]) for r in rows], [.01, .03, .01, .03])
        self.assertEqual([float(r["y_m"]) for r in rows], [.005, .005, .015, .015])
        self.assertIn("DIMENSIONS 3 3 1", vtk.getvalue())
        self.assertIn("SPACING 0.02 0.01 1\nCELL_DATA 4", vtk.getvalue())
        self.assertTrue(vtk.getvalue().endswith("2\n0\n4\n-4\n"))

    def test_protect_inputs_and_existing_output_on_bad_data(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp, "data")
            path.write_text(json.dumps(fixture()))
            before = path.read_bytes()
            other = Path(tmp, "other")
            other.write_bytes(b"invalid")
            for second, output in ((path, path), (other, path.with_suffix(".html"))):
                cmd = [sys.executable, "-B", HERE / "compare.py", path, second, output]
                proc = subprocess.run(cmd, capture_output=True, timeout=10)
                self.assertEqual(proc.returncode, 2)
                self.assertEqual(path.read_bytes(), before)
                self.assertFalse(path.with_suffix(".html").exists())

    @unittest.skipUnless(CLI, "supply toxal-pcb to compare two native runs")
    def test_native_round_trip(self):
        with tempfile.TemporaryDirectory() as tmp:
            paths = []
            for name in ("demo", "shifted"):
                out = Path(tmp, name + ".json")
                out.write_bytes(subprocess.check_output([CLI, HERE / (name + ".pcb1")], timeout=30))
                paths.append(out)
            report = Path(tmp, "compare.html")
            table = Path(tmp, "compare.csv")
            vtk = Path(tmp, "compare.vtk")
            subprocess.run([sys.executable, "-B", HERE / "compare.py", *paths, report,
                            "--csv", table, "--vtk", vtk], check=True, timeout=10)
            for path in paths:
                self.assertIn(hashlib.sha256(path.read_bytes()).hexdigest(), report.read_text(encoding="utf8"))
            self.assertIn("CELL_DATA 1536", vtk.read_text())
            values = [json.loads(path.read_bytes())["temperature_C"] for path in paths]
            rows = list(csv.DictReader(table.read_text().splitlines()))
            self.assertEqual(len(rows), len(values[0]))
            for row, a, b in zip(rows, *values):
                self.assertEqual(float(row["baseline_C"]), a)
                self.assertEqual(float(row["candidate_C"]), b)
                self.assertEqual(float(row["candidate_minus_baseline_K"]), b - a)


if __name__ == "__main__":
    unittest.main()
