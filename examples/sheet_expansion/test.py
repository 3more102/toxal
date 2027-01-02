"""Integration tests, taking the two native executable paths as arguments."""
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from expand import expand, project

HERE = Path(__file__).resolve().parent
PCB = Path(sys.argv.pop(1)).resolve()
SOLVER = Path(sys.argv.pop(1)).resolve()
MATERIAL = HERE / "example_material.json"


class Expansion(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.sheet = self.root / "field.json"
        self.sheet.write_bytes(subprocess.check_output([PCB, HERE / "uniform.pcb1"], timeout=10))
        self.material = self.root / "mat.json"

    def set_material(self, **values):
        data = json.loads(MATERIAL.read_text())
        self.material.write_text(json.dumps({**data, **values}))

    def test_conservative_nonmatching_projection(self):
        self.assertEqual(project([0., 3., 9.], 3, 1, 2, 1), [1., 7.])
        self.assertEqual(project([2., 4., 6., 8.], 2, 2, 1, 3), [3., 5., 7.])
        for mx, my in ((1, 1), (5, 3), (6, 7), (16, 11)):
            projected = project(list(range(15)), 5, 3, mx, my)
            self.assertAlmostEqual(math.fsum(projected)/(mx*my), 7., places=12)

    def test_uniform_expansion_and_contraction(self):
        # 0.24 W / (20 W m^-2 K^-1 * 0.04 m * 0.03 m) = 10 K.
        for reference in (25., 50.):
            self.set_material(stress_free_C=reference)
            for mesh in ([1, 1, 1], [4, 3, 2], [8, 6, 2]):
                with self.subTest(mesh=mesh, reference=reference):
                    field = expand(SOLVER, self.sheet, self.material, mesh)
                    self.assertAlmostEqual(field["sheet_mean_C"], 35., places=9)
                    strain = 15.e-6 * (35 - reference)
                    for point, d in zip(field["nodes_m"], field["displacement_m"], strict=True):
                        self.assertLess(math.dist([strain*x for x in point], d), 2.e-12)
                    self.assertLess(max(field["von_mises_Pa"]), .1)
                    self.assertLess(field["strain_energy_J"], 1.e-16)
                    self.assertLess(field["max_nodal_imbalance_N"], 1.e-5)

    def test_zero_expansion(self):
        self.set_material(alpha_per_K=0)
        result = expand(SOLVER, self.sheet, self.material, [2, 2, 1])
        self.assertEqual(result["peak_displacement_m"], 0.)
        self.assertEqual(result["strain_energy_J"], 0.)

    def test_transfer_nonuniform_and_vtk(self):
        self.sheet.write_bytes(subprocess.check_output([PCB, HERE.parent / "pcb_sheet/demo.pcb1"], timeout=10))
        vtk = self.root / "result.vtk"
        run = subprocess.check_output([sys.executable, "-B", HERE/"expand.py", SOLVER, self.sheet,
                                       "--material", MATERIAL, "--vtk", vtk], timeout=30)
        result = json.loads(run)
        self.assertEqual(result["sheet_sha256"], hashlib.sha256(self.sheet.read_bytes()).hexdigest())
        self.assertGreater(result["strain_energy_J"], 0)
        self.assertGreater(max(result["von_mises_Pa"]), 0)
        self.assertLess(result["max_nodal_imbalance_N"], 1.e-5)
        data = json.loads(self.sheet.read_bytes())
        field = project(data["temperature_C"], 48, 32, 8, 6)
        for tet, delta in zip(result["tetrahedra"], result["delta_K"], strict=True):
            points = [result["nodes_m"][i] for i in tet]
            ix = int(min(p[0] for p in points) * 8/.06 + 1.e-9)
            iy = int(min(p[1] for p in points) * 6/.04 + 1.e-9)
            self.assertAlmostEqual(delta, field[iy*8 + ix] - 25, places=10)
        content = vtk.read_text()
        for expected in ("POINTS 189 double", "CELLS 576 2880", "CELL_TYPES 576",
                         "VECTORS displacement_m double", "SCALARS von_mises_Pa double 1"):
            self.assertIn(expected, content)

    def test_fail_closed(self):
        for values in ({"poisson": .5}, {"young_Pa": -1}, {"thickness_m": True},
                       {"alpha_per_K": float("nan")}, {"extra": 1}, {"stress_free_C": -274},
                       {"alpha_per_K": .001, "stress_free_C": 150}):
            with self.subTest(values=values), self.assertRaises(ValueError):
                self.set_material(**values)
                expand(SOLVER, self.sheet, self.material, [2, 2, 1])
        with self.assertRaises(ValueError):
            expand(SOLVER, self.sheet, MATERIAL, [17, 1, 1])
        self.sheet.write_text('{"nx": 2, "nx": 2}')
        with self.assertRaises(ValueError):
            expand(SOLVER, self.sheet, MATERIAL, [1, 1, 1])
        for payload in ("1 1 1", "1 1 1 .04.03 .001 2e9 .2 .00001 25 35",
                        "1.0000000000000001 1 1 .04 .03 .001 2e9 .2 .00001 25 35",
                        "1 1 1 .04 .03 .001 2e9 .2 .00001 25 35 trailing"):
            proc = subprocess.run([SOLVER], input=payload, text=True, capture_output=True, timeout=10)
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse(proc.stdout)


if __name__ == "__main__":
    unittest.main()
