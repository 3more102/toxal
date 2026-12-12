"""Exercise the imported tensor workflow with Qt and the installed solver."""
from collections import Counter
import hashlib
from itertools import combinations
import json
import math
import os
from pathlib import Path
import sys
import unittest
from zipfile import ZipFile

import test_desktop as harness
from toxal_desktop.mesh_bundle import replay


class TensorStudy(harness.DesktopWorkflow):
    def test_tensor_conductivity_in_gui_and_version_three_replay(self):
        dialog = self.imported_dialog()
        self.assertFalse(dialog.tensor_panel.isVisible())
        dialog.material_kind.setCurrentIndex(1)
        self.assertTrue(dialog.tensor_panel.isVisible())
        self.assertFalse(dialog.k.isEnabled())
        components = ["4", "2", "3", "0", "0", "-.5"]
        for widget, value in zip(dialog.tensor_fields, components):
            widget.setText(value)
        self.assertTrue(self.wait_for_import(dialog, dialog.start), dialog.status.text())
        for i in range(dialog.summary.nodes):
            (x, _, _), temperature = dialog.field.probe(i)
            self.assertAlmostEqual(temperature, 400-100*x, delta=1e-9)
        result_lines = dialog.vtk.read_text(encoding="ascii").splitlines()
        flux_start = result_lines.index("VECTORS heat_flux double") + 1
        flux = [tuple(map(float, row.split())) for row in result_lines[flux_start:]]
        self.assertEqual(len(flux), 12)
        for vector in flux:
            for actual, expected in zip(vector, (400, 0, 0)):
                self.assertAlmostEqual(actual, expected, delta=1e-8)

        bundle = self.directory / "tensor-study.zip"
        self.assertTrue(dialog.bundle_to(bundle), dialog.status.text())
        with ZipFile(bundle) as archive:
            payloads = {name: archive.read(name) for name in archive.namelist()}
        manifest = json.loads(payloads["manifest.json"])
        self.assertEqual(manifest["version"], 3)
        self.assertEqual(manifest["settings"]["conductivity_tensor"], components)
        self.assertIsNone(manifest["settings"]["conductivity"])
        expected = hashlib.sha256(payloads["solution.vtk"]).hexdigest()
        self.assertEqual(replay(bundle, Path(harness.RUNNER)), expected)
        for change in ({"conductivity": "2"}, {"conductivity_tensor": components[:-1]},
                       {"conductivity_tensor": ["5", *components[1:]]},
                       {"conductivity_tensor": ["4", "2", "3", "10", "0", "0"]}):
            with self.subTest(change=change):
                altered = dict(manifest, settings=dict(manifest["settings"], **change))
                bad = self.directory / "rejected-tensor.zip"
                with ZipFile(bad, "w") as archive:
                    for entry, content in payloads.items():
                        archive.writestr(entry, json.dumps(altered) if entry == "manifest.json" else content)
                with self.assertRaises(ValueError):
                    replay(bad, Path(harness.RUNNER))

        dialog.tensor_fields[3].setText("10")
        self.assertFalse(dialog.bundle.isEnabled())
        self.assertFalse(dialog.export.isEnabled())
        self.assertFalse(self.wait_for_import(dialog, dialog.start))
        self.assertIn("cross terms", dialog.status.text())
        self.assertFalse(dialog.bundle_to(bundle))
        dialog.material_kind.setCurrentIndex(0)
        self.assertFalse(dialog.bundle.isEnabled())
        self.assertTrue(dialog.k.isEnabled())


    def test_oblique_tensor_wall_power_and_replay(self):
        dialog = self.imported_dialog()
        u = (1/3, 2/3, 2/3)
        v = (2/3, 1/3, -2/3)
        w = (-2/3, 2/3, -1/3)
        origin = (11, -7, 4)
        records = dialog.source.read_text(encoding="ascii").splitlines()
        for j in range(records.index("$Nodes")+2, records.index("$EndNodes")):
            node, x, y, z = records[j].split()
            xyz = [o + 2*float(x)*a + 3*float(y)*b + .5*float(z)*c
                   for o, a, b, c in zip(origin, u, v, w)]
            records[j] = " ".join([node, *(format(value, ".17g") for value in xyz)])
        dialog.source.write_text("\n".join(records) + "\n", encoding="ascii")
        dialog.material_kind.setCurrentIndex(1)
        # R diag(4,5,2) Rᵀ: the -50 K/m gradient is along the principal
        # direction u (eigenvalue 4), so q = 200 u W/m².
        for widget, numerator in zip(dialog.tensor_fields, (32, 29, 38, 10, -8, 2)):
            widget.setText(format(numerator/9, ".17g"))
        self.assertTrue(self.wait_for_import(dialog, dialog.start), dialog.status.text())

        projected, errors = [], []
        for j in range(dialog.summary.nodes):
            xyz, temperature = dialog.field.probe(j)
            axial = math.fsum((value-o)*a for value, o, a in zip(xyz, origin, u))
            projected.append(axial)
            errors.append(abs(temperature-(400-50*axial)))
        self.assertEqual(len(projected), 12)
        temperature_error = max(errors)
        self.assertLess(temperature_error, 1e-9)

        data = dialog.vtk.read_text(encoding="ascii").splitlines()
        cell_start = data.index("CELLS 12 60") + 1
        cells = [tuple(map(int, row.split()[1:])) for row in data[cell_start:cell_start+12]]
        xyz = [dialog.field.probe(j)[0] for j in range(12)]
        flux_start = data.index("VECTORS heat_flux double") + 1
        flux = [tuple(map(float, row.split())) for row in data[flux_start:]]
        self.assertEqual(len(flux), 12)
        component_error = max(abs(actual-200*a) for row in flux for actual, a in zip(row, u))
        self.assertLess(component_error, 1e-8)
        face_owners = {}
        counts = Counter()
        for index, cell in enumerate(cells):
            for face in combinations(sorted(cell), 3):
                counts[face] += 1
                face_owners[face] = index

        areas, powers = [], []
        for plane, sign in ((0, -1), (2, 1)):
            area_terms, power_terms = [], []
            for face, count in counts.items():
                if count != 1 or not all(abs(projected[j]-plane) < 1e-12 for j in face):
                    continue
                a, b, c = (xyz[j] for j in face)
                d = tuple(y-x for x, y in zip(a, b))
                e = tuple(y-x for x, y in zip(a, c))
                cross = [d[(i+1)%3]*e[(i+2)%3] - d[(i+2)%3]*e[(i+1)%3] for i in range(3)]
                area = math.hypot(*cross)/2
                normal_q = math.fsum(q*n for q, n in zip(flux[face_owners[face]], u))
                area_terms.append(area)
                power_terms.append(sign*area*normal_q)
            self.assertEqual(len(area_terms), 2)
            areas.append(math.fsum(area_terms))
            powers.append(math.fsum(power_terms))
        for area in areas:
            self.assertAlmostEqual(area, 1.5, delta=1e-12)
        self.assertAlmostEqual(powers[0], -300, delta=1e-8)
        self.assertAlmostEqual(powers[1], 300, delta=1e-8)
        self.assertLess(abs(dialog.summary.balance_defect_w), 1e-9)

        bundle = self.directory / "oblique-tensor-study.zip"
        self.assertTrue(dialog.bundle_to(bundle), dialog.status.text())
        expected = hashlib.sha256(dialog.vtk.read_bytes()).hexdigest()
        self.assertEqual(replay(bundle, Path(harness.RUNNER)), expected)
        print(f"Oblique GUI tensor: 12 tets, {temperature_error:.3g} K max error, "
              f"{component_error:.3g} W/m² max flux error, cap W={powers}; exact replay.")

if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python test_imported_tensor_study.py INSTALLED_SOLVER_BIN_DIR")
    name = "toxal-run.exe" if os.name == "nt" else "toxal-run"
    harness.RUNNER = str((Path(sys.argv.pop(1)) / name).resolve(strict=True))
    unittest.main(verbosity=2, defaultTest=[
        "TensorStudy.test_tensor_conductivity_in_gui_and_version_three_replay",
        "TensorStudy.test_oblique_tensor_wall_power_and_replay",
    ])
