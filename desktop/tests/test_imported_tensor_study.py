"""Exercise the imported tensor workflow with Qt and the installed solver."""
from collections import Counter
import csv
import hashlib
from itertools import combinations
import json
import math
import os
import subprocess
from pathlib import Path
import sys
import unittest
from zipfile import ZipFile

import test_desktop as harness
from toxal_desktop.mesh_bundle import replay
from toxal_desktop.mesh_inspection import _reals, _uint


class MeshNumericGrammar(unittest.TestCase):
    def test_counts_are_bounded_ascii_decimals(self):
        self.assertEqual(_uint("00042"), 42)
        self.assertEqual(_uint("9" * 20), 10**20 - 1)
        for token in ("", "0" * 21, "-1", "+1", " 1", "1\n", "1_0", "１", "١", "²"):
            with self.subTest(token=token), self.assertRaises(ValueError):
                _uint(token)

    def test_reals_require_finite_values_and_the_full_token(self):
        self.assertEqual(_reals(" +2.E-3  -.25 17 ", 3), (.002, -.25, 17.0))
        for text in ("", "1 2", "1_000", "1.2.3", "NaN", "-Inf", "1e309", "１"):
            with self.subTest(text=text), self.assertRaises(ValueError):
                _reals(text, 1)


class TensorStudy(harness.DesktopWorkflow):
    def test_structured_exports_refuse_changed_snapshot_or_field(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        source, field = self.win.study_project, self.win.vtk
        original_input, original_field = source.read_bytes(), field.read_bytes()
        vtk, bundle = self.directory / "previous.vtk", self.directory / "previous.zip"
        vtk.write_bytes(b"previous result")
        bundle.write_bytes(b"previous study")

        field.write_bytes(original_field[:-1] + b"x")
        self.assertFalse(self.win.export_to(vtk))
        self.assertFalse(self.win.export_bundle_to(bundle))
        self.assertEqual(vtk.read_bytes(), b"previous result")
        self.assertEqual(bundle.read_bytes(), b"previous study")

        field.write_bytes(original_field)
        source.write_bytes(original_input[:-1] + b"x")
        self.assertFalse(self.win.export_bundle_to(bundle))
        self.assertEqual(bundle.read_bytes(), b"previous study")

        source.write_bytes(original_input)
        self.assertTrue(self.win.export_to(vtk))
        self.assertTrue(self.win.export_bundle_to(bundle))
        self.assertEqual(vtk.read_bytes(), original_field)
        with ZipFile(bundle) as archive:
            self.assertEqual(archive.read("project.toxal"), original_input)
            self.assertEqual(archive.read("solution.vtk"), original_field)

    def test_atomic_export_checks_the_bytes_actually_copied(self):
        dialog = self.imported_dialog()
        self.assertTrue(self.wait_for_import(dialog, dialog.start), dialog.status.text())
        original = dialog.vtk.read_bytes()
        self.assertGreater(len(original), 1)
        path = self.directory / "last-result.vtk"
        path.write_bytes(b"previous export")
        real_export = dialog.atomic_export

        # Model a local write or damaged solver output at copy time, not
        # before a separate validation pass. Preserve both name and size.
        def interleaved_export(source, destination, **kwargs):
            source.write_bytes(original[:-1] + b"x")
            return real_export(source, destination, **kwargs)

        dialog.atomic_export = interleaved_export
        self.assertFalse(dialog.export_to(path))
        self.assertEqual(path.read_bytes(), b"previous export")
        self.assertIn("differs from the accepted field", dialog.status.text())

        dialog.atomic_export = real_export
        for data in (original[:-1], original + b"x"):
            dialog.vtk.write_bytes(data)
            self.assertFalse(dialog.export_to(path))
            self.assertEqual(path.read_bytes(), b"previous export")

        dialog.vtk.write_bytes(original)
        self.assertTrue(dialog.export_to(path), dialog.status.text())
        self.assertEqual(path.read_bytes(), original)

    def test_tensor_conductivity_in_gui_and_version_three_replay(self):
        dialog = self.imported_dialog()
        self.assertFalse(dialog.tensor_panel.isVisible())
        self.assertFalse(dialog.cell_probe.isEnabled())
        self.assertEqual(dialog.cell_probe_text.text(), "")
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
        self.assertFalse(dialog.cell_probe.isEnabled())
        self.assertEqual(dialog.cell_probe_text.text(), "")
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
        self.assertTrue(dialog.cell_probe.isEnabled())
        self.assertEqual(dialog.cell_probe.maximum(), 11)
        material_start = data.index("SCALARS material_id int 1") + 2
        tags = [int(line) for line in data[material_start:material_start + 12]]
        self.assertTrue(dialog.field.material.readonly and dialog.field.heat_flux.readonly)
        exported = self.directory / "oblique-flux.csv"
        self.assertTrue(dialog.export_cells_to(exported), dialog.status.text())
        with exported.open(encoding="ascii", newline="") as stream:
            table = list(csv.reader(stream))[1:]
        self.assertEqual([(int(row[0]), int(row[1]), tuple(map(float, row[2:]))) for row in table],
                         [(i, tag, vector) for i, (tag, vector) in enumerate(zip(tags, flux))])
        for row in table:
            for value, axis in zip(row[2:], u):
                self.assertAlmostEqual(float(value), 200*axis, delta=1e-8)
        for i, exact in enumerate(flux):
            dialog.cell_probe.setValue(i)
            material, vector = dialog.field.probe_cell(i)
            self.assertEqual((material, vector), (tags[i], exact))
            self.assertEqual(dialog.cell_probe_text.text(),
                             f"Volume tag {material} · (qx, qy, qz) = "
                             f"({', '.join(f'{x:.8g}' for x in exact)}) W/m²")
        for i in (-1, 12):
            with self.assertRaises(IndexError):
                dialog.field.probe_cell(i)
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

    @unittest.skipUnless(os.environ.get("TOXAL_TEST_GMSH"), "Optional real Gmsh executable not supplied.")
    def test_real_step_annulus_with_tensor_and_exact_replay(self):
        gmsh = Path(os.environ["TOXAL_TEST_GMSH"]).resolve(strict=True)
        script = self.directory / "tensor-annulus.geo"
        script.write_text(
            'SetFactory("OpenCASCADE");\n'
            'Cylinder(1)={0,0,0,0,0,1000,500};\n'
            'Cylinder(2)={0,0,0,0,0,1000,250};\n'
            'BooleanDifference{Volume{1}; Delete;}{Volume{2}; Delete;}\n'
            'Save "tensor-annulus.step";\n', encoding="ascii")
        subprocess.run([str(gmsh), str(script), "-0", "-v", "2", "-nopopup", "-nt", "1"],
                       cwd=self.directory, check=True, capture_output=True, timeout=20)
        source = self.directory / "tensor-annulus.step"
        original = source.read_bytes()
        dialog = harness.StepStudyDialog(self.win, harness.RUNNER, gmsh, source, self.win._atomic_export)
        self.addCleanup(dialog.close)
        dialog.show()
        # In-plane eigenvalues are 4 ± sqrt(2); the axial eigenvalue is 4.
        # Therefore T=400-100z yields q=(0,0,400) even on insulated walls.
        components = ["3", "5", "4", "1", "0", "0"]
        measured = []
        for spacing, rms_limit in (("0.18", 0.04), ("0.09", 0.015)):
            dialog.size.setText(spacing)
            self.assertTrue(self.convert_step(dialog), dialog.status.toPlainText())
            (hot, cold), free = self.step_caps(dialog.mesh.read_bytes(), 2, (0.0, 1.0))
            study = dialog.load_study()
            self.assertIsNotNone(study)
            study.show()
            try:
                self.select_step_surfaces(study, hot, cold)
                study.material_kind.setCurrentIndex(1)
                for widget, value in zip(study.tensor_fields, components):
                    widget.setText(value)
                self.assertTrue(self.wait_for_import(study, study.start), study.status.text())
                errors = []
                for j in range(study.summary.nodes):
                    (_, _, z), temperature = study.field.probe(j)
                    errors.append((temperature - (400 - 100*z)) ** 2)
                rms = math.sqrt(math.fsum(errors) / len(errors))
                self.assertLess(rms, rms_limit)
                self.assertLess(abs(study.summary.balance_defect_w), 1e-8)
                vtk = study.vtk.read_text(encoding="ascii").splitlines()
                result_csv = self.directory / f"tensor-annulus-cell-flux-{spacing}.csv"
                self.assertTrue(study.export_cells_to(result_csv), study.status.text())
                count = study.summary.tetrahedra
                tag_start = vtk.index("SCALARS material_id int 1") + 2
                flux_start = vtk.index("VECTORS heat_flux double") + 1
                with result_csv.open(encoding="ascii", newline="") as stream:
                    rows = list(csv.reader(stream))[1:]
                self.assertEqual(len(rows), count)
                for i, row in enumerate(rows):
                    self.assertEqual(int(row[0]), i)
                    self.assertEqual(int(row[1]), int(vtk[tag_start+i]))
                    self.assertEqual(tuple(map(float, row[2:])), tuple(map(float, vtk[flux_start+i].split())))
                caps = harness.annulus_cap_fluxes(vtk, study.summary.nodes, count)
                for (area, power), sign in zip(caps, (-1, 1)):
                    self.assertAlmostEqual(area, 3*math.pi/16, delta=0.01)
                    self.assertAlmostEqual(power / (400 * area), sign, delta=0.002)
                bundle = self.directory / f"tensor-annulus-{spacing}.zip"
                self.assertTrue(study.bundle_to(bundle), study.status.text())
                with ZipFile(bundle) as archive:
                    manifest = json.loads(archive.read("manifest.json"))
                self.assertEqual(manifest["version"], 3)
                self.assertEqual(manifest["settings"]["conductivity_tensor"], components)
                expected = hashlib.sha256(study.vtk.read_bytes()).hexdigest()
                self.assertEqual(replay(bundle, Path(harness.RUNNER)), expected)
                self.assertGreater(free, 0)
                measured.append((study.summary.tetrahedra, free, rms))
                print(f"Tensor STEP h={spacing} m: {study.summary.tetrahedra} tets, {free} free DOF, "
                      f"RMS={rms:.8g} K, balance={study.summary.balance_defect_w:.8g} W, "
                      f"cap (m², W)={caps}; exact replay.")
            finally:
                study.close()
        for index in (0, 1):
            self.assertGreater(measured[1][index], measured[0][index])
        self.assertLess(measured[1][2], measured[0][2])
        self.assertEqual(source.read_bytes(), original)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python test_imported_tensor_study.py INSTALLED_SOLVER_BIN_DIR")
    name = "toxal-run.exe" if os.name == "nt" else "toxal-run"
    harness.RUNNER = str((Path(sys.argv.pop(1)) / name).resolve(strict=True))
    unittest.main(verbosity=2, defaultTest=[
        "MeshNumericGrammar",
        "TensorStudy.test_structured_exports_refuse_changed_snapshot_or_field",
        "TensorStudy.test_atomic_export_checks_the_bytes_actually_copied",
        "TensorStudy.test_tensor_conductivity_in_gui_and_version_three_replay",
        "TensorStudy.test_oblique_tensor_wall_power_and_replay",
        "TensorStudy.test_real_step_annulus_with_tensor_and_exact_replay",
    ])
