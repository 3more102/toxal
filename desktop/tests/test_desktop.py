"""Exercise the installed Qt desktop through real widgets and the installed solver."""
from array import array
import csv
import hashlib
from itertools import combinations, product
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QEventLoop, QPoint, QProcess, QSettings, Qt, QTimer
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QFileDialog, QMessageBox, QToolBar

from toxal_desktop.app import Window, configure_application, find_runner
from toxal_desktop.field import NodalField
from toxal_desktop.mesh_inspection import MeshInspection, PhysicalGroup
from toxal_desktop.mesh_bundle import replay
from toxal_desktop.mesh_result import MeshField, MeshSummary
from toxal_desktop.mesh_study import MeshStudyDialog
from toxal_desktop.step_study import StepStudyDialog
from toxal_desktop.step_mesh import _read_surface_bounds


def annulus_cap_fluxes(vtk, nodes, cells):
    """Integrate exported cell flux over the two faceted planar end caps."""
    point_start = vtk.index(f"POINTS {nodes} double") + 1
    xyz = [tuple(map(float, row.split())) for row in vtk[point_start:point_start + nodes]]
    cell_start = vtk.index(f"CELLS {cells} {5*cells}") + 1
    flux_start = vtk.index("VECTORS heat_flux double") + 1
    caps = {0.0: {}, 1.0: {}}
    for i in range(cells):
        qz = float(vtk[flux_start + i].split()[2])
        vertices = tuple(map(int, vtk[cell_start + i].split()[1:]))
        for face in combinations(vertices, 3):
            a, b, c = (xyz[j] for j in face)
            for z, orientation in ((0.0, -1), (1.0, 1)):
                if not all(abs(point[2] - z) < 1e-12 for point in (a, b, c)):
                    continue
                area = abs((b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])) / 2
                key = tuple(sorted(face))
                if area <= 0.0 or key in caps[z]:
                    raise ValueError("Degenerate or repeated annulus end-cap face.")
                caps[z][key] = (area, orientation*area*qz)
    return tuple((math.fsum(a for a, _ in faces.values()),
                  math.fsum(power for _, power in faces.values()))
                 for faces in caps.values())


class DesktopWorkflow(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])
        configure_application(cls.app)
        cls.app.setQuitOnLastWindowClosed(False)

    def setUp(self):
        self.files = tempfile.TemporaryDirectory()
        self.directory = Path(self.files.name)
        self.win = Window(RUNNER)
        self.win.show()
        self.app.processEvents()

    def tearDown(self):
        self.win.dirty = False
        self.win.close()
        self.files.cleanup()

    def click_action(self, action):
        button = self.win.findChild(QToolBar).widgetForAction(action)
        QTest.mouseClick(button, Qt.MouseButton.LeftButton)

    def wait_for_study(self, start, *, inspection=False):
        signal = self.win.mesh_inspection_finished if inspection else self.win.study_finished
        loop = QEventLoop()
        outcomes = []

        def done(ok):
            outcomes.append(ok)
            loop.quit()

        signal.connect(done)
        timer = QTimer()
        timer.setSingleShot(True)
        timer.timeout.connect(loop.quit)
        timer.start(45000)
        try:
            start()
            if not outcomes:
                loop.exec()
            self.assertEqual(len(outcomes), 1, "Timed out waiting for the solver")
            return outcomes[0]
        finally:
            timer.stop()
            signal.disconnect(done)

    def test_product_branding_uses_current_settings_identity(self):
        self.assertTrue(self.win.windowTitle().endswith("Toxal Thermal"))
        self.assertEqual(self.app.applicationDisplayName(), "Toxal Thermal")
        self.assertEqual(self.app.organizationName(), "TOXAL Multiphysics")
        self.assertEqual(self.app.applicationName(), "TOXAL Thermal")

    def isolated_solver_preferences(self):
        filename = str(self.directory / "solver-prefs.ini")

        def settings():
            return QSettings(filename, QSettings.Format.IniFormat)

        replacement = patch("toxal_desktop.app.QSettings", side_effect=settings)
        replacement.start().Status = QSettings.Status
        self.addCleanup(replacement.stop)
        return settings

    def test_locate_solver_only_remembers_a_working_selection(self):
        settings = self.isolated_solver_preferences()
        original = self.win.runner
        self.win.runner = None
        with patch.object(QFileDialog, "getOpenFileName", return_value=(original, "")):
            self.win.runner_action.trigger()
        self.assertIn("Solver selected: toxal-run ", self.win.statusBar().currentMessage())
        self.assertEqual(settings().value("solver/verified_path"), original)
        with patch.object(QFileDialog, "getOpenFileName", return_value=(sys.executable, "")):
            self.win.runner_action.trigger()
        self.assertIn("Solver was not changed", self.win.console.toPlainText())
        self.assertIn("did not report a Toxal SDK version", self.win.console.toPlainText())
        self.assertEqual(self.win.runner, original)
        self.assertEqual(settings().value("solver/verified_path"), original)
        with patch.object(QFileDialog, "getOpenFileName", return_value=("", "")):
            self.win.runner_action.trigger()
        self.assertEqual(self.win.runner, original)
        self.assertEqual(settings().value("solver/verified_path"), original)

        self.win.close()
        self.win = Window()
        self.win.show()
        self.assertEqual(self.win.runner, original)
        self.assertTrue(self.wait_for_study(lambda: self.click_action(self.win.run_action)))

    def test_missing_solver_can_be_relocated_without_losing_an_accepted_study(self):
        settings = self.isolated_solver_preferences()()
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        field = self.win.view.canvas.field
        missing = str(self.directory / "moved-solver" / Path(RUNNER).name)
        self.win.runner = missing
        settings.setValue("solver/verified_path", missing)
        settings.sync()
        with patch.object(QFileDialog, "getOpenFileName", return_value=("", "")) as picker:
            self.click_action(self.win.run_action)
            picker.assert_called_once()
        self.assertIsNone(self.win.job)
        self.assertIs(self.win.view.canvas.field, field)
        self.assertTrue(self.win.export_action.isEnabled())
        self.assertEqual(settings.value("solver/verified_path"), missing)
        self.assertIn("unavailable", self.win.console.toPlainText())

        with patch.object(QFileDialog, "getOpenFileName", return_value=(str(RUNNER), "")):
            self.assertTrue(self.wait_for_study(lambda: self.click_action(self.win.run_action)))
        self.assertEqual(self.win.runner, RUNNER)
        self.assertEqual(settings.value("solver/verified_path"), RUNNER)
        self.assertIsNot(self.win.view.canvas.field, field)
        self.assertTrue(self.win.export_action.isEnabled())

    def test_saved_solver_precedes_discovery_but_explicit_launch_takes_priority(self):
        settings = self.isolated_solver_preferences()()
        name = Path(RUNNER).name
        sibling = self.directory / name
        sibling.touch()
        explicit = self.directory / "launch override"
        settings.setValue("solver/verified_path", str(RUNNER))
        settings.sync()
        with (patch.object(sys, "executable", str(self.directory / "python")),
              patch.object(sys, "argv", [str(self.directory / "toxal-desktop")]),
              patch("toxal_desktop.app.shutil.which", return_value="path-result") as lookup):
            self.assertEqual(find_runner(explicit), str(explicit.resolve()))
            self.assertEqual(find_runner(None), str(RUNNER))
            self.assertEqual(settings.value("solver/verified_path"), str(RUNNER))
            settings.setValue("solver/verified_path", str(self.directory / "missing runner"))
            settings.setValue("solver/path", str(RUNNER))
            settings.sync()
            self.assertEqual(find_runner(None), str(sibling))
            lookup.assert_not_called()
            sibling.unlink()
            self.assertEqual(find_runner(None), str(RUNNER))
            settings.remove("solver/path")
            settings.sync()
            self.assertEqual(find_runner(None), "path-result")
            lookup.assert_called_once_with(name)

    def test_inspect_mesh_with_installed_runner_keeps_existing_solve(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        field = self.win.view.canvas.field
        project = self.win.editor.text()
        accepted = self.win.study_output
        data = Path(__file__).resolve().parents[2] / "tests" / "data"
        named = self.directory / "شبكة part.msh"
        named.write_bytes((data / "unit_tetrahedron41.msh").read_bytes())
        with patch.object(QFileDialog, "getOpenFileName", return_value=(str(named), "")):
            self.assertTrue(self.wait_for_study(lambda: self.click_action(self.win.mesh_action),
                                               inspection=True))
        details = self.win.mesh_details.toPlainText()
        self.assertIn("Inspection only", details)
        self.assertIn("4 nodes · 1 tetrahedra · 4 exterior faces", details)
        self.assertIn("Surface 101 · fixed-temperature · 1 elements", details)
        self.assertIn("Volume 11 · solid · 1 elements", details)
        self.assertEqual(project, self.win.editor.text())
        self.assertFalse(self.win.dirty)
        self.assertIs(field, self.win.view.canvas.field)
        self.assertEqual(accepted, self.win.study_output)
        self.assertTrue(self.win.bundle_action.isEnabled())

        bad = self.directory / "invalid.msh"
        bad.write_text("not a mesh\n", encoding="ascii")
        self.assertFalse(self.wait_for_study(lambda: self.win.inspect_mesh(bad), inspection=True))
        self.assertFalse(self.win.mesh_details.isVisible())
        self.assertIn("Expected Gmsh", self.win.console.toPlainText())
        self.assertIs(field, self.win.view.canvas.field)

        def start_and_cancel():
            self.win.inspect_mesh(named)
            self.assertEqual(self.win.cancel_action.text(), "Cancel inspection")
            self.win.cancel_action.trigger()

        self.assertFalse(self.wait_for_study(start_and_cancel, inspection=True))
        self.assertIn("Inspection cancelled", self.win.statusBar().currentMessage())
        self.assertTrue(self.win.mesh_action.isEnabled())
        self.assertIs(field, self.win.view.canvas.field)

    def imported_dialog(self, source=None):
        fixture = (Path(__file__).resolve().parents[2] /
                   "examples/gmsh_diffusion_3d/two_layer_wall.msh")
        if source is None:
            source = self.directory / "شبكة wall.msh"
            source.write_bytes(fixture.read_bytes())
        dialog = MeshStudyDialog(self.win, RUNNER, source, self.win._atomic_export)
        self.addCleanup(dialog.close)
        for widget, value in zip(dialog.inputs, ("2", "101", "400", "102", "300")):
            widget.setText(value)
        dialog.show()
        return dialog

    def wait_for_import(self, dialog, start):
        loop = QEventLoop()
        outcomes = []

        def done(ok):
            outcomes.append(ok)
            loop.quit()

        dialog.finished_study.connect(done)
        timer = QTimer()
        timer.setSingleShot(True)
        timer.timeout.connect(loop.quit)
        timer.start(15000)
        try:
            start()
            if not outcomes:
                loop.exec()
            self.assertEqual(len(outcomes), 1, "Timed out waiting for imported solve.")
            return outcomes[0]
        finally:
            timer.stop()
            dialog.finished_study.disconnect(done)

    def test_imported_mesh_widget_solve_probe_and_export(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        structured = self.win.view.canvas.field
        original_project = self.win.editor.text()
        dialog = self.imported_dialog()
        original_mesh = dialog.source.read_bytes()
        self.assertTrue(self.wait_for_import(dialog, lambda: QTest.mouseClick(
            dialog.solve, Qt.MouseButton.LeftButton)))
        self.assertIn("12 nodes · 12 tetrahedra", dialog.status.text())
        self.assertIn(hashlib.sha256(original_mesh).hexdigest(), dialog.status.text())
        self.assertEqual(dialog.input.read_bytes(), original_mesh)
        self.assertLess(abs(dialog.summary.balance_defect_w), 1e-9)
        for i in range(12):
            dialog.probe.setValue(i)
            (x, _, _), t = dialog.field.probe(i)
            self.assertAlmostEqual(t, 400 - 100*x, delta=1e-9)
            self.assertIn(f"{t:.8g} K", dialog.probe_text.text())
        target = self.directory / "result.vtk"
        self.assertTrue(dialog.export_to(target))
        self.assertEqual(target.read_bytes(), dialog.vtk.read_bytes())
        self.assertFalse(dialog.export_to(dialog.vtk))
        self.assertEqual(dialog.source.read_bytes(), original_mesh)
        self.assertIs(self.win.view.canvas.field, structured)
        self.assertEqual(self.win.editor.text(), original_project)
        self.assertTrue(self.win.bundle_action.isEnabled())

        # Even a valid previous result is not available after changed inputs.
        snapshot = target.read_bytes()
        dialog.tag_b.setText("999")
        self.assertFalse(dialog.export.isEnabled())
        self.assertFalse(self.wait_for_import(dialog, dialog.start))
        self.assertIn("select exterior", dialog.status.text())
        self.assertFalse(dialog.export_to(target))
        self.assertEqual(target.read_bytes(), snapshot)
        self.assertIs(self.win.view.canvas.field, structured)

    def test_imported_nodal_csv_uses_accepted_mesh_field_and_invalidates_on_edit(self):
        dialog = self.imported_dialog()
        target = self.directory / "عقد الحرارة.csv"
        self.assertFalse(dialog.node_csv.isEnabled())
        self.assertFalse(dialog.export_nodes_to(target))
        self.assertFalse(target.exists())
        self.assertTrue(self.wait_for_import(dialog, dialog.start), dialog.status.text())
        self.assertTrue(dialog.node_csv.isEnabled())

        original_mesh = dialog.source.read_bytes()
        destination_alias = self.directory / "alias.csv"
        if os.name != "nt":
            os.link(dialog.source, destination_alias)
            self.assertFalse(dialog.export_nodes_to(destination_alias))
            self.assertEqual(dialog.source.read_bytes(), original_mesh)
            destination_alias.unlink()
            destination_alias.symlink_to(dialog.source)
            self.assertFalse(dialog.export_nodes_to(destination_alias))
        self.assertFalse(dialog.export_nodes_to(self.directory / "nodes.vtk"))
        self.assertFalse(dialog.export_nodes_to(self.directory / "missing" / "nodes.csv"))

        with patch.object(QFileDialog, "getSaveFileName", return_value=(str(target.with_suffix("")), "")):
            QTest.mouseClick(dialog.node_csv, Qt.MouseButton.LeftButton)
        with target.open(encoding="ascii", newline="") as stream:
            rows = list(csv.reader(stream))
        self.assertEqual(rows[0], ["node_index", "x_m", "y_m", "z_m", "temperature_K"])
        self.assertEqual(len(rows), dialog.summary.nodes + 1)
        for i, row in enumerate(rows[1:]):
            self.assertEqual(int(row[0]), i)
            position, value = dialog.field.probe(i)
            self.assertEqual(tuple(map(float, row[1:])), (*position, value))
            self.assertAlmostEqual(value, 400 - 100*position[0], delta=1e-9)

        before = target.read_bytes()
        # The CSV represents the validated in-memory field, not a reread of
        # the native scratch file or a measurement at an arbitrary position.
        dialog.vtk.write_bytes(b"replaced scratch result")
        self.assertTrue(dialog.export_nodes_to(target))
        self.assertEqual(target.read_bytes(), before)
        dialog.t_b.setText("350")
        self.assertFalse(dialog.node_csv.isEnabled())
        self.assertFalse(dialog.export_nodes_to(target))
        self.assertEqual(target.read_bytes(), before)
        self.assertTrue(self.wait_for_import(dialog, dialog.start), dialog.status.text())
        self.assertTrue(dialog.export_nodes_to(target))
        with target.open(encoding="ascii", newline="") as stream:
            rows = list(csv.reader(stream))[1:]
        for row in rows:
            self.assertAlmostEqual(float(row[4]), 400 - 50*float(row[1]), delta=1e-9)
        self.assertEqual(dialog.source.read_bytes(), original_mesh)

    def test_imported_cell_csv_exports_flux_in_native_cell_order(self):
        dialog = self.imported_dialog()
        target = self.directory / "فيض حراري.csv"
        self.assertFalse(dialog.cell_csv.isEnabled())
        self.assertFalse(dialog.export_cells_to(target))
        self.assertTrue(self.wait_for_import(dialog, dialog.start), dialog.status.text())
        self.assertTrue(dialog.cell_csv.isEnabled())
        with patch.object(QFileDialog, "getSaveFileName", return_value=(str(target.with_suffix("")), "")):
            QTest.mouseClick(dialog.cell_csv, Qt.MouseButton.LeftButton)
        with target.open(encoding="ascii", newline="") as stream:
            rows = list(csv.reader(stream))
        self.assertEqual(rows[0], ["cell_index", "volume_tag", "qx_W_m2", "qy_W_m2", "qz_W_m2"])
        self.assertEqual(len(rows), 13)
        self.assertEqual(sorted(int(row[1]) for row in rows[1:]), [11] * 6 + [22] * 6)
        for i, row in enumerate(rows[1:]):
            tag, flux = dialog.field.probe_cell(i)
            self.assertEqual((int(row[0]), int(row[1]), tuple(map(float, row[2:]))), (i, tag, flux))
            for actual, expected in zip(flux, (200, 0, 0)):
                self.assertAlmostEqual(actual, expected, delta=1e-9)

        previous = target.read_bytes()
        dialog.k.setText("4")
        self.assertFalse(dialog.cell_csv.isEnabled())
        self.assertFalse(dialog.export_cells_to(target))
        self.assertEqual(target.read_bytes(), previous)
        self.assertTrue(self.wait_for_import(dialog, dialog.start), dialog.status.text())
        self.assertTrue(dialog.export_cells_to(target))
        with target.open(encoding="ascii", newline="") as stream:
            for row in list(csv.reader(stream))[1:]:
                self.assertAlmostEqual(float(row[2]), 400, delta=1e-9)

    def test_imported_mesh_bundle_exact_replay_and_corruption_refusal(self):
        dialog = self.imported_dialog()
        original_mesh = dialog.source.read_bytes()
        self.assertTrue(self.wait_for_import(dialog, dialog.start))
        dialog.source.write_bytes(b"external input has changed after the accepted run")
        bundle = self.directory / "study.zip"
        second = self.directory / "deterministic.zip"
        self.assertTrue(dialog.bundle_to(bundle))
        self.assertTrue(dialog.bundle_to(second))
        self.assertEqual(bundle.read_bytes(), second.read_bytes())
        with ZipFile(bundle) as archive:
            self.assertEqual(archive.read("input.msh"), original_mesh)
            self.assertEqual(archive.read("solver-result.txt"), dialog.accepted_output)
            self.assertEqual(archive.read("solution.vtk"), dialog.vtk.read_bytes())
            payloads = {name: archive.read(name) for name in archive.namelist()}
        expected = hashlib.sha256(payloads["solution.vtk"]).hexdigest()
        self.assertEqual(replay(bundle, Path(RUNNER)), expected)
        proc = subprocess.run([sys.executable, "-m", "toxal_desktop.mesh_bundle",
                               str(bundle), "--runner", RUNNER], capture_output=True,
                              check=True, timeout=30)
        self.assertIn(expected, proc.stdout.decode("ascii"))
        self.assertEqual(replay(bundle, Path(RUNNER)), expected)
        manifest = json.loads(payloads["manifest.json"])
        altered_settings = json.loads(payloads["manifest.json"])
        altered_settings["settings"]["temperature_a"] = "450"
        for name, altered, message in (
            ("mesh digest", dict(payloads, **{"input.msh": b"X" + original_mesh[1:]}),
             "digest mismatch"),
            ("trailing entry", dict(payloads, **{"unknown.txt": b"x"}), "unexpected"),
            ("solver settings", dict(payloads, **{"manifest.json": json.dumps(altered_settings)}),
             "summary differs"),
            ("duplicate keys", dict(payloads, **{"manifest.json": b'{"version":1,"version":1}'}),
             "duplicate field"),
        ):
            with self.subTest(case=name):
                bad = self.directory / "rejected.zip"
                with ZipFile(bad, "w") as archive:
                    for entry, content in altered.items():
                        archive.writestr(entry, content)
                with self.assertRaisesRegex(ValueError, "(?i)" + message):
                    replay(bad, Path(RUNNER))
        self.assertEqual(manifest["version"], 1)
        self.assertNotIn("additional", manifest["settings"])
        self.assertEqual(manifest["entries"]["solution.vtk"]["sha256"], expected)
        old = bundle.read_bytes()
        dialog.vtk.write_bytes(payloads["solution.vtk"] + b"\n")
        self.assertFalse(dialog.bundle_to(bundle))
        self.assertEqual(bundle.read_bytes(), old)
        dialog.t_a.setText("500")
        self.assertFalse(dialog.bundle.isEnabled())
        self.assertFalse(dialog.bundle_to(bundle))

    def test_three_temperature_surfaces_in_gui_and_exact_zip_replay(self):
        fixture = (Path(__file__).resolve().parents[2] /
                   "examples/gmsh_diffusion_3d/two_layer_wall.msh")
        source = self.directory / "three temperatures.msh"
        source.write_text(fixture.read_text(encoding="ascii").replace(
            "$Nodes\n12\n", "$Nodes\n16\n200 2 0 0\n201 3 0 0\n202 2 1 0\n203 2 0 1\n",
        ).replace("$Elements\n16\n", "$Elements\n18\n").replace(
            "$EndElements", "17 4 2 33 1 200 201 202 203\n18 2 2 103 1 200 201 202\n$EndElements",
        ), encoding="ascii")
        groups = (PhysicalGroup(2, 101, 2, "Hot"), PhysicalGroup(2, 102, 2, "Cold"),
                  PhysicalGroup(2, 103, 1, "Separate"), PhysicalGroup(3, 33, 1, "Volume"))
        dialog = MeshStudyDialog(self.win, RUNNER, source, self.win._atomic_export,
                                 inspected_groups=groups, surface_bounds={103: "x = 2 m"})
        self.addCleanup(dialog.close)
        dialog.show()
        self.select_step_surfaces(dialog, "101", "102")
        QTest.mouseClick(dialog.add_surface, Qt.MouseButton.LeftButton)
        _, menu, temperature = dialog.additional_rows[0]
        self.assertEqual(menu.findData("33"), -1)
        menu.setCurrentIndex(menu.findData("103"))
        self.assertEqual(menu.toolTip(), "x = 2 m")
        temperature.setText("350")
        self.assertTrue(self.wait_for_import(dialog, dialog.start), dialog.status.text())
        self.assertEqual(dialog.summary.nodes, 16)
        for i in range(16):
            (x, _, _), t = dialog.field.probe(i)
            self.assertAlmostEqual(t, 350 if x >= 2 else 400-100*x, delta=1e-9)
        bundle = self.directory / "multi-surface.zip"
        self.assertTrue(dialog.bundle_to(bundle), dialog.status.text())
        with ZipFile(bundle) as archive:
            payloads = {name: archive.read(name) for name in archive.namelist()}
        manifest = json.loads(payloads["manifest.json"])
        self.assertEqual(manifest["version"], 2)
        self.assertEqual(manifest["settings"]["additional"], [["103", "350"]])
        self.assertEqual(replay(bundle, Path(RUNNER)),
                         hashlib.sha256(payloads["solution.vtk"]).hexdigest())
        for invalid in ([["0101", "350"]], [], [["103", "NaN"]], [["103", "350", "extra"]]):
            with self.subTest(settings=invalid):
                manifest["settings"]["additional"] = invalid
                bad = self.directory / "invalid.zip"
                with ZipFile(bad, "w") as archive:
                    for name, data in payloads.items():
                        archive.writestr(name, json.dumps(manifest) if name == "manifest.json" else data)
                with self.assertRaises(ValueError):
                    replay(bad, Path(RUNNER))

        temperature.setText("351")
        self.assertFalse(dialog.export.isEnabled())
        self.assertFalse(dialog.bundle.isEnabled())
        self.assertFalse(dialog.bundle_to(bundle))
        QTest.mouseClick(dialog.remove_surface, Qt.MouseButton.LeftButton)
        self.assertFalse(dialog.additional_rows)
        self.assertFalse(dialog.bundle.isEnabled())
        self.assertFalse(self.wait_for_import(dialog, dialog.start))
        self.assertIn("Unanchored", dialog.status.text())

    def convert_step(self, dialog, cancel=False):
        loop = QEventLoop()
        results = []

        def done(ok):
            results.append(ok)
            loop.quit()

        timer = QTimer()
        timer.setSingleShot(True)
        timer.timeout.connect(loop.quit)
        dialog.converted.connect(done)
        try:
            timer.start(80000)
            QTest.mouseClick(dialog.convert, Qt.MouseButton.LeftButton)
            if cancel:
                dialog.cancel()
            if not results:
                loop.exec()
            self.assertEqual(len(results), 1, "Timed out waiting for STEP conversion.")
            return results[0]
        finally:
            timer.stop()
            dialog.converted.disconnect(done)

    def step_caps(self, converted, axis, planes):
        # Identify tags and constrained nodes from the triangle coordinates.
        rows = converted.decode("ascii").splitlines()
        i = rows.index("$Nodes")
        nodes = {int(cols[0]): float(cols[axis + 1]) for cols in
                 (row.split() for row in rows[i + 2:rows.index("$EndNodes")])}
        i = rows.index("$Elements")
        ends = {plane: set() for plane in planes}
        fixed = set()
        for row in rows[i + 2:rows.index("$EndElements")]:
            _, kind, count, *fields = map(int, row.split())
            if kind == 2:
                for plane, found in ends.items():
                    if all(abs(nodes[uid] - plane) < 1e-12 for uid in fields[count:]):
                        found.add(fields[0])
                        fixed.update(fields[count:])
        self.assertTrue(all(len(ids) == 1 for ids in ends.values()))
        tags = tuple(str(next(iter(ends[plane]))) for plane in planes)
        self.assertEqual(len(set(tags)), 2)
        return tags, len(nodes) - len(fixed)

    def test_step_surface_bounds_must_match_verified_tags(self):
        bounds = self.directory / "bounds.txt"
        prefix = "TOXAL_STEP_BOUNDS 1\n"
        a, b = "5 0 0 0 0 1 2\n", "8 1 0 0 1 1 2\n"
        groups = (PhysicalGroup(2, 5, 1, ""), PhysicalGroup(2, 8, 1, ""))
        bounds.write_text(prefix + b + a, encoding="ascii")
        self.assertEqual(_read_surface_bounds(bounds, groups), (
            (5, (0, 0, 0, 0, 1, 2)), (8, (1, 0, 0, 1, 1, 2))))
        for bad in (a, a+a, a+b.replace("8", "9", 1), a+b.replace(" 1", " NaN", 1),
                    a+b.replace("8 1", "8 2"), a+b+" "*65536):
            with self.subTest(report=bad[:80]):
                bounds.write_text(prefix + bad, encoding="ascii")
                with self.assertRaises(ValueError):
                    _read_surface_bounds(bounds, groups)

    def select_step_surfaces(self, study, hot, cold):
        for menu, tag in ((study.tag_a, hot), (study.tag_b, cold)):
            index = menu.findData(tag)
            self.assertGreater(index, 0)
            menu.setCurrentIndex(index)
        study.k.setText("2")
        study.t_a.setText("400")
        study.t_b.setText("300")

    @unittest.skipUnless(os.environ.get("TOXAL_TEST_GMSH"), "Optional real Gmsh executable not supplied.")
    def test_real_step_dialog_converts_then_solves(self):
        gmsh = Path(os.environ["TOXAL_TEST_GMSH"]).resolve(strict=True)
        script = self.directory / "step-box.geo"
        script.write_text('SetFactory("OpenCASCADE");\nBox(1)={0,0,0,100,60,40};\n'
                          'Save "block.step";\n', encoding="ascii")
        subprocess.run([str(gmsh), str(script), "-0", "-v", "2", "-nopopup", "-nt", "1"],
                       cwd=self.directory, check=True, capture_output=True, timeout=20)
        source = self.directory / "block.step"
        original = source.read_bytes()
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        structured = self.win.view.canvas.field
        dialog = StepStudyDialog(self.win, RUNNER, gmsh, source, self.win._atomic_export)
        self.addCleanup(dialog.close)
        dialog.show()

        self.assertFalse(self.convert_step(dialog, cancel=True))
        self.assertFalse(dialog.solve.isEnabled())
        self.assertFalse(dialog.export.isEnabled())
        self.assertIn("cancelled", dialog.status.toPlainText().lower())
        self.assertTrue(self.convert_step(dialog))
        self.assertIn("to (0.1, 0.06, 0.04) · m", dialog.status.toPlainText())
        self.assertTrue(dialog.solve.isEnabled())
        converted = dialog.mesh.read_bytes()
        study = dialog.load_study()
        self.assertIsNotNone(study)
        study.show()
        try:
            (group_a, group_b), _ = self.step_caps(converted, 0, (0.0, 0.1))
            bounds = dict(dialog.conversion.surface_bounds)
            for tag, x in ((group_a, 0.0), (group_b, 0.1)):
                lo_x, lo_y, lo_z, hi_x, hi_y, hi_z = bounds[int(tag)]
                for actual, exact in zip((lo_x, lo_y, lo_z, hi_x, hi_y, hi_z),
                                         (x, 0, 0, x, 0.06, 0.04)):
                    self.assertAlmostEqual(actual, exact, delta=5e-7)
                label = dialog.conversion.describe_bounds()[int(tag)]
                self.assertIn(f"CAD surface {tag} bounds: {label}", dialog.status.toPlainText())
                index = study.tag_a.findData(tag)
                self.assertEqual(study.tag_a.itemData(index, Qt.ItemDataRole.ToolTipRole), label)
            self.assertEqual(study.tag_a.count(), 7)  # Six exterior surfaces, plus the prompt.
            self.assertEqual(study.tag_a.currentData(), "")
            self.assertFalse(study.tag_a.isEditable())
            study.t_a.setText("400")
            study.t_b.setText("300")
            self.assertFalse(self.wait_for_import(study, study.start))
            self.assertFalse(study.export.isEnabled())
            self.select_step_surfaces(study, group_a, group_a)
            self.assertFalse(self.wait_for_import(study, study.start))
            self.assertFalse(study.bundle.isEnabled())
            self.select_step_surfaces(study, group_a, group_b)
            self.assertEqual(study.tag_b.toolTip(), dialog.conversion.describe_bounds()[int(group_b)])
            self.assertTrue(self.wait_for_import(study, study.start))
            self.assertLess(abs(study.summary.balance_defect_w), 1e-8)
            for i in range(study.summary.nodes):
                (x, _, _), t = study.field.probe(i)
                self.assertAlmostEqual(t, 400 - 1000*x, delta=5e-8)
            self.assertTrue(study.bundle_to(self.directory / "step-thermal.zip"))
            study.tag_b.setCurrentIndex(0)
            self.assertFalse(study.export.isEnabled())
            self.assertFalse(study.bundle.isEnabled())
        finally:
            study.close()
        self.assertEqual(source.read_bytes(), original)
        self.assertIs(structured, self.win.view.canvas.field)
        dialog.size.setText("0.00001")
        self.assertIsNone(dialog.load_study())
        self.assertFalse(self.convert_step(dialog))
        self.assertEqual(dialog.mesh.read_bytes(), converted)
        self.assertFalse(dialog.export.isEnabled())

    @unittest.skipUnless(os.environ.get("TOXAL_TEST_GMSH"), "Optional real Gmsh executable not supplied.")
    def test_real_step_annulus_refines_axial_heat(self):
        gmsh = Path(os.environ["TOXAL_TEST_GMSH"]).resolve(strict=True)
        script = self.directory / "annulus.geo"
        script.write_text(
            'SetFactory("OpenCASCADE");\n'
            'Cylinder(1)={0,0,0,0,0,1000,500};\n'
            'Cylinder(2)={0,0,0,0,0,1000,250};\n'
            'BooleanDifference{Volume{1}; Delete;}{Volume{2}; Delete;}\n'
            'Save "annulus.step";\n', encoding="ascii")
        subprocess.run([str(gmsh), str(script), "-0", "-v", "2", "-nopopup", "-nt", "1"],
                       cwd=self.directory, check=True, capture_output=True, timeout=20)
        source = self.directory / "annulus.step"
        original = source.read_bytes()
        dialog = StepStudyDialog(self.win, RUNNER, gmsh, source, self.win._atomic_export)
        self.addCleanup(dialog.close)
        dialog.show()
        measured = []
        for spacing, rms_limit in (("0.18", 0.035), ("0.09", 0.015)):
            dialog.size.setText(spacing)
            self.assertTrue(self.convert_step(dialog), dialog.status.toPlainText())
            (hot, cold), free = self.step_caps(dialog.mesh.read_bytes(), 2, (0.0, 1.0))
            study = dialog.load_study()
            self.assertIsNotNone(study)
            study.show()
            try:
                self.assertEqual(study.tag_a.count(), 5)
                self.select_step_surfaces(study, hot, cold)
                self.assertTrue(self.wait_for_import(study, study.start))
                nodes = self.directory / f"annulus-{spacing}.csv"
                self.assertTrue(study.export_nodes_to(nodes), study.status.text())
                errors = []
                with nodes.open(encoding="ascii", newline="") as stream:
                    rows = csv.reader(stream)
                    self.assertEqual(next(rows), ["node_index", "x_m", "y_m", "z_m", "temperature_K"])
                    for i, (node, x, y, z, temperature) in enumerate(rows):
                        self.assertEqual(int(node), i)
                        point, accepted = study.field.probe(i)
                        self.assertEqual((tuple(map(float, (x, y, z))), float(temperature)), (point, accepted))
                        errors.append((float(temperature) - (400 - 100*float(z))) ** 2)
                self.assertEqual(len(errors), study.summary.nodes)
                rms = math.sqrt(math.fsum(errors) / len(errors))
                self.assertLess(rms, rms_limit)
                self.assertLess(abs(study.summary.balance_defect_w), 1e-8)
                vtk = study.vtk.read_text(encoding="ascii").splitlines()
                caps = annulus_cap_fluxes(vtk, study.summary.nodes, study.summary.tetrahedra)
                for (area, power), sign in zip(caps, (-1, 1)):
                    # Do not penalize the solver for the faceted approximation
                    # of the exact circular-cap area 3*pi/16.
                    self.assertGreater(area, 0.0)
                    self.assertLess(abs(area - 3*math.pi/16), 0.01)
                    self.assertLess(abs(power/(200*area) - sign), 0.002)
                if not measured:
                    # Keep geometry, temperatures and the native balance scalar
                    # unchanged while reducing all exported axial cell fluxes.
                    # The cap oracle must detect this independently.
                    mutated = vtk[:]
                    start = mutated.index("VECTORS heat_flux double") + 1
                    for i in range(start, len(mutated)):
                        qx, qy, qz = map(float, mutated[i].split())
                        mutated[i] = f"{qx} {qy} {0.9*qz}"
                    bad = annulus_cap_fluxes(mutated, study.summary.nodes, study.summary.tetrahedra)
                    for (area, power), sign in zip(bad, (-1, 1)):
                        self.assertGreater(abs(power/(200*area) - sign), 0.09)
                self.assertGreater(free, 0)
                measured.append((study.summary.tetrahedra, free, rms))
                print(f"STEP annulus h={spacing} m: {study.summary.tetrahedra} tetrahedra, "
                      f"{study.summary.nodes} nodes, {free} free DOF, RMS={rms:.8g} K, "
                      f"balance={study.summary.balance_defect_w:.8g} W; "
                      f"cap area and outward heat (m², W)={caps}.")
            finally:
                study.close()
        self.assertGreater(measured[1][0], measured[0][0])
        self.assertGreater(measured[1][1], measured[0][1])
        self.assertLess(measured[1][2], measured[0][2])
        self.assertEqual(source.read_bytes(), original)

    def test_imported_mesh_cancel_and_validation(self):
        dialog = self.imported_dialog()
        dialog.tag_b.setText("101")
        self.assertFalse(self.wait_for_import(dialog, dialog.start))
        self.assertIn("different positive", dialog.status.text())
        dialog.tag_b.setText("102")

        def start_then_cancel():
            dialog.start()
            self.assertFalse(dialog.export.isEnabled())
            dialog.cancel()

        self.assertFalse(self.wait_for_import(dialog, start_then_cancel))
        self.assertIn("cancelled", dialog.status.text().lower())
        self.assertTrue(dialog.solve.isEnabled())
        self.assertFalse(dialog.export.isEnabled())
        self.assertTrue(self.wait_for_import(dialog, dialog.start))

    def test_imported_mesh_rejects_corrupted_result(self):
        dialog = self.imported_dialog()
        self.assertTrue(self.wait_for_import(dialog, dialog.start))
        contents = dialog.vtk.read_text(encoding="ascii")
        for name, altered in (
            ("truncated", contents[:-1]),
            ("trailing", contents + "1"),
            ("wrong type", contents.replace("CELL_TYPES 12\n10", "CELL_TYPES 12\n11", 1)),
            ("bad flux", contents.rsplit("\n", 2)[0] + "\ninf 0 0\n"),
            ("changed temperature bounds", contents.replace("LOOKUP_TABLE default\n300",
                                                            "LOOKUP_TABLE default\n200", 1)),
        ):
            with self.subTest(case=name), self.assertRaises(ValueError):
                self.assertNotEqual(contents, altered)
                bad = self.directory / "bad.vtk"
                bad.write_text(altered, encoding="ascii")
                MeshField.read(bad, dialog.summary)
            with self.subTest(case=name, mode="replay"), self.assertRaises(ValueError):
                MeshField.validate(bad, dialog.summary)
        self.assertIsNone(MeshField.validate(dialog.vtk, dialog.summary))
        with self.assertRaises(ValueError):
            MeshSummary.read(b"TOXAL_MESH_RESULT 99\n")

    def test_mesh_response_decoder_rejects_invalid_metadata(self):
        data = Path(__file__).resolve().parents[2] / "tests" / "data" / "unit_tetrahedron.msh"
        report = subprocess.run([RUNNER, "inspect-mesh", str(data)], capture_output=True,
                                check=True, timeout=15).stdout
        self.assertEqual(MeshInspection.read(report).tetrahedra, 1)
        for old, new in (
            (b"TOXAL_MESH 1", b"TOXAL_MESH 2"),
            (b"nodes 4", b"nodes 4\nnodes 4"),
            (b"nodes 4", b"nodes -4"),
            (b"bounds_min 0 0 0", b"bounds_min nan 0 0"),
            (b"bounds_max 1 1 1", b"bounds_max 0 0 0"),
            (b"worst_tetrahedron 0", b"worst_tetrahedron 1"),
            (b"group 3 42 1 736f6c6964", b"group 3 42 2 736f6c6964"),
            (b"736f6c6964", b"z"),
            (b"736f6c6964", b"7"),
        ):
            with self.subTest(old=old, new=new), self.assertRaises(ValueError):
                self.assertIn(old, report)
                MeshInspection.read(report.replace(old, new, 1))

    def test_create_save_reopen_solve_probe_and_export(self):
        project = self.directory / "قياس thermal model.toxal"
        exported = self.directory / "exported.vtk"
        field = self.win.editor.fields["project"]
        field.selectAll()
        QTest.keyClicks(field, "thermal-wall")
        with patch.object(QFileDialog, "getSaveFileName", return_value=(str(project), "")):
            self.click_action(self.win.save_action)
        self.assertTrue(project.is_file(), self.win.console.toPlainText())
        self.assertFalse(self.win.dirty)
        self.click_action(self.win.new_action)
        self.assertEqual(field.text(), "untitled")
        with patch.object(QFileDialog, "getOpenFileName", return_value=(str(project), "")):
            self.click_action(self.win.open_action)
        self.assertEqual(field.text(), "thermal-wall")
        self.assertTrue(self.wait_for_study(lambda: self.click_action(self.win.run_action)),
                        self.win.console.toPlainText())
        self.assertIn("Convective power 75 W", self.win.summary.text())
        view = self.win.view
        self.assertEqual(len(view.canvas.field.values), 108)
        for normal in range(3):
            view.plane.setCurrentIndex(normal)
            view.slider.setValue(view.slider.maximum())
            index = [0, 0, 0]
            index[normal] = view.slider.value()
            # Click the center of an actual node sample in the displayed axes.
            index[view.canvas.u] = (view.canvas.w - 1) // 2
            index[view.canvas.v] = (view.canvas.h - 1) // 2
            rect = view.canvas.plot_rect()
            point = QPoint(round(rect.left() + rect.width() * index[view.canvas.u] / (view.canvas.w - 1)),
                           round(rect.bottom() - rect.height() * index[view.canvas.v] / (view.canvas.h - 1)))
            QTest.mouseClick(view.canvas, Qt.MouseButton.LeftButton, pos=point)
            actual = float(view.probe.text().split()[-2])
            x = view.canvas.field.axes[0][index[0]]
            self.assertAlmostEqual(actual, 400 - 150 * x, delta=2e-7)
        with patch.object(QFileDialog, "getSaveFileName", return_value=(str(exported), "")):
            self.win.export_action.trigger()
        self.assertEqual(exported.read_bytes(), self.win.vtk.read_bytes())
        self.win.editor.fields["nx"].setText("10")
        self.assertFalse(self.win.export_action.isEnabled())
        self.assertIsNone(self.win.view.canvas.field)
        self.assertTrue(self.win.dirty)

    def test_thin_box_fill_plot_is_readable_without_changing_data(self):
        view = self.win.view
        canvas = view.canvas
        self.win.editor.fields["ly"].setText("0.005")
        self.win.editor.fields["relative"].setText("1e-11")
        self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
        view.plane.setCurrentIndex(2)
        original = canvas.plot_rect()
        self.assertAlmostEqual(original.width() / original.height(), 100)
        original_csv = self.directory / "original.csv"
        self.assertTrue(self.win.export_slice_to(original_csv))
        accepted_vtk = self.win.vtk.read_bytes()
        canvas.probe_node(2, 1)
        selected = view.probe.text()

        # Thin slices are hard to select accurately at physical aspect ratio.
        QTest.mouseClick(view.fill_plot, Qt.MouseButton.LeftButton)
        fitted = canvas.plot_rect()
        self.assertGreater(fitted.height(), 4 * original.height())
        self.assertIn("not to scale", view.fill_plot.toolTip().lower())
        self.assertEqual(canvas.selected, (2, 1))
        self.assertEqual(view.probe.text(), selected)

        point = QPoint(round(fitted.left() + fitted.width() * 3 / (canvas.w - 1)),
                       round(fitted.bottom() - fitted.height() / (canvas.h - 1)))
        QTest.mouseClick(canvas, Qt.MouseButton.LeftButton, pos=point)
        self.assertEqual(canvas.selected, (3, 1))
        self.assertAlmostEqual(float(view.probe.text().split()[-2]),
                               400 - 150 * (3 / 16), delta=2e-7)
        fitted_csv = self.directory / "fitted.csv"
        self.assertTrue(self.win.export_slice_to(fitted_csv))
        self.assertEqual(original_csv.read_bytes(), fitted_csv.read_bytes())
        self.assertEqual(self.win.vtk.read_bytes(), accepted_vtk)

        QTest.mouseClick(view.fill_plot, Qt.MouseButton.LeftButton)
        self.assertEqual(canvas.plot_rect(), original)
        self.win.editor.fields["ly"].setText("0.01")
        self.assertFalse(view.fill_plot.isEnabled())

    def test_box_temperature_probe_works_with_keyboard_only(self):
        canvas = self.win.view.canvas
        self.assertEqual(canvas.focusPolicy(), Qt.FocusPolicy.NoFocus)
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        self.assertEqual(canvas.focusPolicy(), Qt.FocusPolicy.StrongFocus)
        canvas.setFocus()
        self.assertTrue(canvas.hasFocus())

        QTest.keyClick(canvas, Qt.Key.Key_Return)
        i, j = canvas.selected
        self.assertEqual((i, j), ((canvas.w - 1) // 2, (canvas.h - 1) // 2))
        self.assertIn(" K", self.win.view.probe.text())
        previous = self.win.view.probe.text()
        QTest.keyClick(canvas, Qt.Key.Key_Right)
        self.assertEqual(canvas.selected, (i + 1, j))
        self.assertNotEqual(self.win.view.probe.text(), previous)
        for _ in range(canvas.h + 1):
            QTest.keyClick(canvas, Qt.Key.Key_Up)
        self.assertEqual(canvas.selected, (i + 1, canvas.h - 1))

        self.win.view.plane.setCurrentIndex(0)
        self.assertIsNone(canvas.selected)
        QTest.keyClick(canvas, Qt.Key.Key_Space)
        self.assertEqual(canvas.selected, ((canvas.w - 1) // 2, (canvas.h - 1) // 2))
        self.win.editor.fields["lx"].setText("0.45")
        self.assertEqual(canvas.focusPolicy(), Qt.FocusPolicy.NoFocus)

    def test_copy_stationary_slice_probe_reading(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        view = self.win.view
        view.canvas.probe_node(0, 0)
        reading = view.probe.text()
        self.assertTrue(view.probe.textInteractionFlags() & Qt.TextInteractionFlag.TextSelectableByKeyboard)
        self.assertTrue(view.probe.textInteractionFlags() & Qt.TextInteractionFlag.TextSelectableByMouse)
        self.assertIn(" K", reading)
        clipboard = QApplication.clipboard()
        clipboard.setText("not a probe")
        view.probe.setFocus()
        view.probe.setSelection(0, len(reading))
        QTest.keyClick(view.probe, Qt.Key.Key_C, Qt.KeyboardModifier.ControlModifier)
        self.assertEqual(clipboard.text(), reading)
        self.win.editor.fields["lx"].setText("0.45")
        self.assertNotEqual(view.probe.text(), reading)

    def test_copy_box_study_summary_uses_only_the_accepted_result(self):
        clipboard = QApplication.clipboard()
        clipboard.setText("untouched")
        action = self.win.copy_summary_action
        self.assertFalse(action.isEnabled())
        action.trigger()
        self.assertEqual(clipboard.text(), "untouched")

        self.win.editor.fields["project"].setText("thermal-wall")
        self.win.editor.fields["source"].setText("80")
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        self.assertTrue(action.isEnabled())
        action.trigger()
        self.assertIn("Project: thermal-wall", clipboard.text())
        self.assertIn("Study: heat", clipboard.text())
        self.assertIn(self.win.summary.text(), clipboard.text())
        self.assertIn("Generated heat 10 W", clipboard.text())
        self.assertIn("Copied", self.win.statusBar().currentMessage())

        self.win.editor.fields["source"].setText("120")
        self.assertFalse(action.isEnabled())
        clipboard.setText("after-edit")
        action.trigger()
        self.assertEqual(clipboard.text(), "after-edit")

    def test_box_summary_records_accepted_size_and_grid(self):
        fields = self.win.editor.fields
        for key, value in (("lx", "0.25"), ("ly", "0.5"), ("lz", "1.25"),
                           ("nx", "3"), ("ny", "5"), ("nz", "7")):
            fields[key].setText(value)
        self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
        self.win.copy_summary_action.trigger()
        for report in (self.win.summary.text(), QApplication.clipboard().text()):
            self.assertIn("Box size (X × Y × Z): 0.25 × 0.5 × 1.25 m", report)
            self.assertIn("Grid divisions (X × Y × Z): 3 × 5 × 7", report)

    def test_box_summary_exposes_signed_heat_budget(self):
        self.win.editor.fields["source"].setText("80")
        self.win.editor.set_boundary("ymin", "outward_flux", "16")
        self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
        records = dict(line.split(" ", 1)
                       for line in self.win.study_output.decode("ascii").splitlines()[1:])
        # 0.5 m cube: 80 W/m³ times its volume; 16 W/m² over one face.
        self.assertAlmostEqual(float(records["generated_W"]), 10.0, places=8)
        self.assertAlmostEqual(float(records["neumann_out_W"]), 4.0, places=8)
        self.assertLess(float(records["fixed_out_W"]), 0)
        outward = sum(float(records[key]) for key in
                      ("neumann_out_W", "convection_out_W", "fixed_out_W"))
        self.assertAlmostEqual(outward, float(records["generated_W"]), places=8)
        summary = self.win.summary.text()
        for label, key in (
            ("Generated heat", "generated_W"),
            ("Prescribed outward flux power", "neumann_out_W"),
            ("Convective power", "convection_out_W"),
            ("Fixed-temperature power", "fixed_out_W"),
        ):
            self.assertIn(f"{label} {float(records[key]):.8g} W", summary)
        self.assertIn("Outward power is positive", summary)

    def test_slice_export_suggests_project_plane_and_index(self):
        self.win.editor.fields["project"].setText("thermal-wall")
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        view = self.win.view
        for plane, level, filename in (
                (2, 1, "thermal-wall-heat-slice-z001.csv"),
                (0, 5, "thermal-wall-heat-slice-x005.csv"),
                (0, 8, "thermal-wall-heat-slice-x008.csv")):
            with self.subTest(filename=filename):
                view.plane.setCurrentIndex(plane)
                view.slider.setValue(level)
                with patch.object(QFileDialog, "getSaveFileName", return_value=("", "")) as picker:
                    self.win.export_slice_dialog()
                self.assertEqual(picker.call_args.args[2], filename)
                self.assertTrue(self.win.slice_export_action.isEnabled())

    def test_export_visible_slice_csv_tracks_plane_level_and_accepted_field(self):
        project = self.directory / "wall.toxal"
        dest = self.directory / "درجة الحرارة.csv"
        self.assertTrue(self.win.save_to(project))
        project_bytes = project.read_bytes()
        self.assertFalse(self.win.slice_export_action.isEnabled())
        self.assertFalse(self.win.export_slice_to(dest))
        self.assertFalse(dest.exists())
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        view = self.win.view
        self.assertTrue(self.win.slice_export_action.isEnabled())
        self.assertFalse(self.win.export_slice_to(project))
        self.assertEqual(project.read_bytes(), project_bytes)
        if os.name != "nt":
            link = self.directory / "slice-link.csv"
            link.symlink_to(project)
            self.assertFalse(self.win.export_slice_to(link))
            self.assertEqual(project.read_bytes(), project_bytes)
        self.assertFalse(self.win.export_slice_to(self.directory))

        # The grid sizes differ by axis, so swapping orientation or indexing
        # cannot silently pass. Replacing the same CSV also exercises atomic output.
        for normal, index, count, fixed in (
                (0, 8, 12, 0.5), (1, 1, 27, 1/6), (2, 2, 36, 0.5)):
            with self.subTest(normal=normal):
                view.plane.setCurrentIndex(normal)
                view.slider.setValue(index)
                requested = dest.with_suffix("") if normal == 0 else dest
                with patch.object(QFileDialog, "getSaveFileName", return_value=(str(requested), "")):
                    self.win.slice_export_action.trigger()
                with dest.open(newline="", encoding="ascii") as stream:
                    rows = list(csv.reader(stream))
                self.assertEqual(rows[0], ["x_m", "y_m", "z_m", "temperature_K"])
                self.assertEqual(len(rows[1:]), count)
                points = set()
                for row in rows[1:]:
                    x, y, z, t = map(float, row)
                    point = (x, y, z)
                    points.add(point)
                    self.assertAlmostEqual(point[normal], fixed)
                    self.assertAlmostEqual(t, 400 - 150*x, delta=2e-7)
                self.assertEqual(len(points), count)
                dimensions = [range(9), range(4), range(3)]
                dimensions[normal] = (index,)
                self.assertEqual({tuple(round(v, 12) for v in point) for point in points},
                                 {(round(i/16, 12), round(j/6, 12), round(k/4, 12))
                                  for i, j, k in product(*dimensions)})

        before = dest.read_bytes()
        self.win.editor.fields["nx"].setText("10")
        self.assertFalse(self.win.slice_export_action.isEnabled())
        self.assertFalse(self.win.export_slice_to(dest))
        self.assertEqual(dest.read_bytes(), before)
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        self.assertTrue(self.win.slice_export_action.isEnabled())
        self.assertTrue(self.win.export_slice_to(dest))
        self.assertNotEqual(dest.read_bytes(), before)

    def test_box_legend_shows_one_color_for_uniform_temperature(self):
        view = self.win.view
        canvas = view.canvas
        axes = [[0.0, 1.0]] * 3
        for values in ([325.0] * 8, [325.0, 375.0] * 4):
            with self.subTest(uniform=values[0] == values[1]):
                view.set_field(NodalField(axes, array("d", values)))
                QApplication.processEvents()
                pixmap = canvas.grab()
                img = pixmap.toImage()
                scale = pixmap.devicePixelRatio()
                left = img.pixelColor(round(55 * scale), round((canvas.height() - 24) * scale))
                right = img.pixelColor(round((canvas.width() - 55) * scale),
                                       round((canvas.height() - 24) * scale))
                if values[0] == values[1]:
                    self.assertEqual(left, canvas.image.pixelColor(0, 0))
                    self.assertEqual(left, right)
                else:
                    self.assertNotEqual(left, right)

    def test_repeat_box_solve_keeps_compared_slice_until_model_changes(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        view = self.win.view
        view.plane.setCurrentIndex(0)
        view.slider.setValue(view.slider.maximum())
        self.assertEqual(view.slider.value(), 8)
        first = self.directory / "first.csv"
        second = self.directory / "second.csv"
        self.assertTrue(self.win.export_slice_to(first))
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        self.assertTrue(self.win.export_slice_to(second))
        self.assertEqual((view.canvas.normal, view.canvas.level), (0, 8))
        self.assertEqual(first.read_bytes(), second.read_bytes())
        self.win.editor.fields["nx"].setText("10")
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        self.assertEqual(view.slider.value(), 5)

    def test_repeat_box_solve_keeps_node_probe_only_on_same_slice(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        view = self.win.view
        view.plane.setCurrentIndex(0)
        view.slider.setValue(2)
        rect = view.canvas.plot_rect()
        point = QPoint(round(rect.center().x()), round(rect.center().y()))
        QTest.mouseClick(view.canvas, Qt.MouseButton.LeftButton, pos=point)
        selected = view.canvas.selected
        first_reading = view.probe.text()
        self.assertIsNotNone(selected)
        self.assertIn(" K", first_reading)

        previous_field = view.canvas.field
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        self.assertIsNot(view.canvas.field, previous_field)
        self.assertEqual(view.canvas.selected, selected)
        self.assertEqual(view.probe.text(), first_reading)

        view.slider.setValue(3)
        self.assertIsNone(view.canvas.selected)
        self.assertNotEqual(view.probe.text(), first_reading)
        self.win.editor.fields["nx"].setText("10")
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        self.assertIsNone(view.canvas.selected)
        self.assertEqual(view.slider.value(), 5)

    def test_box_exports_retry_after_unavailable_folder_without_changing_chosen_name(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        accepted = self.win.view.canvas.field
        vtk = self.win.vtk.read_bytes()
        unavailable = self.directory / "unavailable folder"
        for action, suffix in ((self.win.export_action, ".VTK"),
                               (self.win.slice_export_action, ".CSV"),
                               (self.win.bundle_action, ".ZIP")):
            with self.subTest(format=suffix):
                intended = self.directory / ("résultat " + suffix)
                wrong_name = intended.with_name(intended.name + suffix.lower())
                wrong_name.write_bytes(b"another file")
                with patch.object(QFileDialog, "getSaveFileName", return_value=(str(unavailable / intended.name), "")):
                    action.trigger()
                self.assertFalse(unavailable.exists())
                diagnostic = self.win.statusBar().currentMessage()
                self.assertIn(intended.name, diagnostic)
                self.assertIn("Choose an existing, writable folder", diagnostic)
                self.assertIs(accepted, self.win.view.canvas.field)
                self.assertTrue(action.isEnabled())
                with (patch.object(QFileDialog, "getSaveFileName", return_value=(str(intended), "")),
                      patch.object(QMessageBox, "question") as unnecessary_prompt):
                    action.trigger()
                    unnecessary_prompt.assert_not_called()
                self.assertEqual(wrong_name.read_bytes(), b"another file")
                if suffix == ".VTK":
                    self.assertEqual(intended.read_bytes(), vtk)
                elif suffix == ".CSV":
                    self.assertTrue(intended.read_bytes().startswith(b"x_m,y_m,z_m,temperature_K\n"))
                else:
                    with ZipFile(intended) as archive:
                        self.assertEqual(archive.read("solution.vtk"), vtk)

    def test_box_export_asks_before_overwriting_a_path_with_an_added_suffix(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        requested = self.directory / "existing export"
        destination = requested.with_suffix(".vtk")
        destination.write_bytes(b"previous export")
        buttons = QMessageBox.StandardButton
        with patch.object(QFileDialog, "getSaveFileName", return_value=(str(requested), "")):
            with patch.object(QMessageBox, "question", return_value=buttons.No) as confirm:
                self.win.export_action.trigger()
                confirm.assert_called_once()
                self.assertIn(destination.name, confirm.call_args.args[2])
                self.assertEqual(confirm.call_args.args[-1], buttons.No)
            self.assertEqual(destination.read_bytes(), b"previous export")
            self.assertFalse(requested.exists())
            with patch.object(QMessageBox, "question", return_value=buttons.Yes):
                self.win.export_action.trigger()
            self.assertEqual(destination.read_bytes(), self.win.vtk.read_bytes())

    def test_study_zip_replays_the_exact_accepted_input_and_field(self):
        self.assertFalse(self.win.bundle_action.isEnabled())
        project = self.directory / "saved.toxal"
        self.assertTrue(self.win.save_to(project))
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        self.assertTrue(self.win.bundle_action.isEnabled())
        original_project = project.read_bytes()
        self.assertFalse(self.win.export_bundle_to(project))
        self.assertEqual(project.read_bytes(), original_project)

        archive = self.directory / "study bundle.zip"
        with patch.object(QFileDialog, "getSaveFileName", return_value=(str(archive), "")):
            self.win.bundle_action.trigger()
        self.assertTrue(archive.is_file())
        with ZipFile(archive) as zipped:
            self.assertEqual(set(zipped.namelist()),
                             {"manifest.json", "project.toxal", "solution.vtk", "solver-result.txt"})
            manifest = json.loads(zipped.read("manifest.json"))
            self.assertEqual((manifest["format"], manifest["version"]), ("toxal.study-bundle", 1))
            self.assertEqual(set(manifest["entries"]), {"project.toxal", "solution.vtk", "solver-result.txt"})
            for name, entry in manifest["entries"].items():
                content = zipped.read(name)
                self.assertEqual(entry, {
                    "bytes": len(content), "sha256": hashlib.sha256(content).hexdigest(),
                })
            restored = self.directory / "restored.toxal"
            restored.write_bytes(zipped.read("project.toxal"))
            replay = self.directory / "replayed.vtk"
            results = subprocess.run(
                [RUNNER, "solve", str(restored), "--vtk", str(replay)],
                capture_output=True, check=True, timeout=30,
            )
            self.assertEqual(results.stdout, zipped.read("solver-result.txt"))
            self.assertEqual(replay.read_bytes(), zipped.read("solution.vtk"))
        self.win.editor.fields["k"].setText("3")
        self.assertFalse(self.win.bundle_action.isEnabled())
        self.assertFalse(self.win.export_bundle_to(self.directory / "stale.zip"))

    def test_box_bundle_verifier_checks_export_and_refuses_tampering(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        bundle = self.directory / "study – دراسة.zip"
        self.assertTrue(self.win.export_bundle_to(bundle))
        with ZipFile(bundle) as archive:
            members = {name: archive.read(name) for name in archive.namelist()}
        manifest = json.loads(members["manifest.json"])

        def run(path, *flags):
            return subprocess.run([sys.executable, "-m", "toxal_desktop.study_bundle", str(path), *flags],
                                  capture_output=True, text=True, check=False, timeout=30)

        observed = run(bundle)
        self.assertEqual(observed.returncode, 0, observed.stderr)
        self.assertIn("solver not run", observed.stdout)
        self.assertIn(manifest["entries"]["solution.vtk"]["sha256"], observed.stdout)
        observed = run(bundle, "--runner", RUNNER)
        self.assertEqual(observed.returncode, 0, observed.stderr)
        self.assertIn("Exact replay", observed.stdout)
        bundle_bytes = bundle.read_bytes()
        for mode, flags in (("integrity", ()), ("exact_replay", ("--runner", RUNNER))):
            with self.subTest(mode=mode):
                observed = run(bundle, "--json", *flags)
                self.assertEqual(observed.returncode, 0, observed.stderr)
                self.assertEqual(observed.stderr, "")
                self.assertEqual(json.loads(observed.stdout), {
                    "schema_version": 1, "mode": mode, "ok": True,
                    "vtk_sha256": manifest["entries"]["solution.vtk"]["sha256"],
                })
        self.assertEqual(bundle.read_bytes(), bundle_bytes)
        restored = self.directory / "استعادة.TOXAL"
        observed = run(bundle, "--restore-project", str(restored), "--json")
        self.assertEqual(observed.returncode, 0, observed.stderr)
        self.assertEqual(json.loads(observed.stdout), {
            "schema_version": 1, "mode": "restore_project", "ok": True,
            "vtk_sha256": manifest["entries"]["solution.vtk"]["sha256"],
        })
        self.assertEqual(restored.read_bytes(), members["project.toxal"])
        self.assertTrue(self.win.open_path(restored))
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        self.assertEqual(self.win.vtk.read_bytes(), members["solution.vtk"])
        restored.write_bytes(b"existing project")
        observed = run(bundle, "--restore-project", str(restored))
        self.assertEqual(observed.returncode, 1)
        self.assertEqual(restored.read_bytes(), b"existing project")
        self.assertEqual(bundle.read_bytes(), bundle_bytes)

        def rewrite(name, changed):
            path = self.directory / name
            with ZipFile(path, "w") as archive:
                for member, contents in changed.items():
                    archive.writestr(member, contents)
            return path

        vtk = members["solution.vtk"]
        modified = rewrite("altered.zip", {**members, "solution.vtk": bytes([vtk[0] ^ 1]) + vtk[1:]})
        observed = run(modified)
        self.assertEqual(observed.returncode, 1)
        self.assertIn("digest mismatch", observed.stderr)
        observed = run(modified, "--json")
        self.assertEqual(observed.returncode, 1)
        failure = json.loads(observed.stdout)
        self.assertEqual(set(failure), {"schema_version", "mode", "ok", "error"})
        self.assertEqual((failure["schema_version"], failure["mode"], failure["ok"]), (1, "integrity", False))
        self.assertIn("digest mismatch", failure["error"])
        no_output = self.directory / "not-restored.toxal"
        observed = run(modified, "--restore-project", str(no_output))
        self.assertEqual(observed.returncode, 1)
        self.assertIn("digest mismatch", observed.stderr)
        self.assertFalse(no_output.exists())
        self.assertEqual(list(self.directory.glob(".toxal-restore-*")), [])

        extra = rewrite("extra.zip", {**members, "extra.txt": b"not in the format"})
        observed = run(extra)
        self.assertEqual(observed.returncode, 1)
        self.assertIn("archive entries", observed.stderr)

        duplicate = b'{"version": 2, ' + members["manifest.json"].lstrip()[1:]
        changed = rewrite("duplicate.zip", {**members, "manifest.json": duplicate})
        observed = run(changed)
        self.assertEqual(observed.returncode, 1)
        self.assertIn("Duplicate field", observed.stderr)

        # Integrity is not provenance: recomputing self-declared hashes can
        # pass that mode but cannot reproduce the archived solver output.
        report = members["solver-result.txt"] + b"changed\n"
        manifest["entries"]["solver-result.txt"] = {
            "bytes": len(report), "sha256": hashlib.sha256(report).hexdigest(),
        }
        altered = rewrite("rehashed.zip", {**members, "solver-result.txt": report,
                                          "manifest.json": json.dumps(manifest).encode()})
        self.assertEqual(run(altered).returncode, 0)
        observed = run(altered, "--runner", RUNNER)
        self.assertEqual(observed.returncode, 1)
        self.assertIn("Solver summary differs", observed.stderr)
        observed = run(altered, "--runner", RUNNER, "--json")
        self.assertEqual(observed.returncode, 1)
        self.assertEqual(json.loads(observed.stdout), {
            "schema_version": 1, "mode": "exact_replay", "ok": False,
            "error": "Solver summary differs from the archived study.",
        })

    def test_file_menu_restores_bundle_without_replacing_active_project(self):
        path = self.directory / "active.toxal"
        self.assertTrue(self.win.save_to(path))
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        bundle = self.directory / "archive.zip"
        self.assertTrue(self.win.export_bundle_to(bundle))
        with ZipFile(bundle) as zipped:
            expected = zipped.read("project.toxal")
        self.win.editor.fields["k"].setText("3")
        current = self.win.editor.text()
        root = self.directory / "نسخة محفوظة"
        dest = Path(str(root) + ".toxal")
        with (patch.object(QFileDialog, "getOpenFileName", return_value=(str(bundle), "")),
              patch.object(QFileDialog, "getSaveFileName", return_value=(str(root), "")),
              patch.object(QMessageBox, "question") as prompt):
            self.win.restore_action.trigger()
            self.assertEqual(dest.read_bytes(), expected)
            self.assertIn("Restored project", self.win.statusBar().currentMessage())
            dest.write_text("keep existing", encoding="ascii")
            self.win.restore_action.trigger()
            self.assertEqual(dest.read_text(encoding="ascii"), "keep existing")
            self.assertIn("already exists", self.win.statusBar().currentMessage())
            prompt.assert_not_called()
        with (patch.object(QFileDialog, "getOpenFileName", return_value=("", "")),
              patch.object(QFileDialog, "getSaveFileName") as save_picker):
            self.win.restore_action.trigger()
            save_picker.assert_not_called()
        self.assertEqual(self.win.path, path)
        self.assertTrue(self.win.dirty)
        self.assertEqual(self.win.editor.text(), current)

    def test_missing_new_field_keeps_only_previous_accepted_result(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        returned_summary = self.win.study_output
        previous_vtk = self.win.vtk
        previous_field = self.win.view.canvas.field
        previous_summary = self.win.summary.text()
        self.assertTrue(previous_vtk.is_file())

        class SummaryOnlyProcess(QProcess):
            def setProgram(self, _program):
                super().setProgram(sys.executable)

            def setArguments(self, _arguments):
                super().setArguments(["-c", "import sys; sys.stdout.buffer.write(" + repr(returned_summary) + ")"])

        with patch("toxal_desktop.app.QProcess", SummaryOnlyProcess):
            self.assertFalse(self.wait_for_study(self.win.start_solve))
        self.assertTrue(previous_vtk.is_file())
        self.assertEqual(self.win.vtk, previous_vtk)
        self.assertIs(self.win.view.canvas.field, previous_field)
        self.assertEqual(self.win.summary.text(), previous_summary)
        self.assertIn("Showing the previous accepted study", self.win.statusBar().currentMessage())
        self.assertTrue(self.win.export_action.isEnabled())
        self.assertTrue(self.win.slice_export_action.isEnabled())
        self.assertTrue(self.win.bundle_action.isEnabled())
        archive = self.directory / "retained.zip"
        self.assertTrue(self.win.export_bundle_to(archive))
        self.assertTrue(self.win.result_notice.isVisible())  # Export status is unrelated.
        self.assertIn("previous accepted study", self.win.result_notice.text())
        self.win.copy_summary_action.trigger()
        self.assertIn("previous accepted study", QApplication.clipboard().text())
        with ZipFile(archive) as bundle:
            self.assertEqual(bundle.read("solver-result.txt"), returned_summary)
            self.assertEqual(bundle.read("solution.vtk"), previous_vtk.read_bytes())
        self.assertEqual(list(Path(self.win.workspace.name).glob("study-*")), [previous_vtk.parent])
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        self.assertNotEqual(self.win.vtk, previous_vtk)
        self.assertFalse(self.win.result_notice.isVisible())
        self.assertFalse(previous_vtk.exists())
        self.assertTrue(self.win.vtk.is_file())

    def test_repeat_solve_cancel_and_exit_preserve_result_until_model_edit(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        previous = self.win.vtk

        class RepeatProcess(QProcess):
            script = "import sys; sys.stderr.write('synthetic solve failure'); sys.exit(4)"

            def setProgram(self, _program):
                super().setProgram(sys.executable)

            def setArguments(self, _arguments):
                super().setArguments(["-c", self.script])

        with patch("toxal_desktop.app.QProcess", RepeatProcess):
            self.assertFalse(self.wait_for_study(self.win.start_solve))
        self.assertEqual(self.win.vtk, previous)
        self.assertIn("synthetic solve failure", self.win.console.toPlainText())

        class MissingRepeatProcess(QProcess):
            def setProgram(process, _program):
                QProcess.setProgram(process, str(self.directory / "missing-repeat-solver"))

        with patch("toxal_desktop.app.QProcess", MissingRepeatProcess):
            self.assertFalse(self.wait_for_study(self.win.start_solve))
        self.assertEqual(self.win.vtk, previous)
        self.assertIn("Showing the previous accepted study", self.win.statusBar().currentMessage())

        def start_and_cancel():
            self.click_action(self.win.run_action)
            self.assertTrue(self.win.job.waitForStarted(5000))
            self.assertEqual(self.win.vtk, previous)
            self.assertFalse(self.win.export_action.isEnabled())
            self.click_action(self.win.cancel_action)

        with (patch.object(RepeatProcess, "script", "import time; time.sleep(30)"),
              patch("toxal_desktop.app.QProcess", RepeatProcess)):
            self.assertFalse(self.wait_for_study(start_and_cancel))
        self.assertIn("Solve cancelled. Showing the previous accepted study", self.win.statusBar().currentMessage())
        self.assertTrue(self.win.bundle_action.isEnabled())
        self.assertTrue(previous.is_file())
        self.win.editor.fields["lx"].setText("0.137")
        self.assertFalse(previous.exists())
        self.assertFalse(self.win.bundle_action.isEnabled())
        self.assertIsNone(self.win.view.canvas.field)

    def test_structured_summary_must_match_its_field_and_protocol(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        original = self.win.study_output
        field_path = self.directory / "accepted.vtk"
        field_path.write_bytes(self.win.vtk.read_bytes())
        values = dict(line.split() for line in original.decode("ascii").splitlines()[1:])
        fixtures = (
            original.replace(b"tetrahedra " + values["tetrahedra"].encode(), b"tetrahedra 1"),
            original.replace(b"max_K " + values["max_K"].encode(), b"max_K 999"),
            original.replace(b"convection_out_W " + values["convection_out_W"].encode(),
                             b"convection_out_W nan"),
            original.replace(b"generated_W " + values["generated_W"].encode(),
                             b"generated_W 12345"),
            original.replace(b"balance_defect_W " + values["balance_defect_W"].encode(),
                             b"balance_defect_W -54321"),
            original + b"iterations 0\n",
            original + b"x" * 4096,
        )

        def run_response(payload):
            class FieldAndSummaryProcess(QProcess):
                def setProgram(self, _program):
                    super().setProgram(sys.executable)

                def setArguments(self, arguments):
                    super().setArguments([
                        "-c", "import shutil, sys; shutil.copyfile(sys.argv[1], sys.argv[2]); "
                        "sys.stdout.buffer.write(" + repr(payload) + ")",
                        str(field_path), arguments[-1],
                    ])

            with patch("toxal_desktop.app.QProcess", FieldAndSummaryProcess):
                return self.wait_for_study(self.win.start_solve)

        self.win.new_project()
        for payload in fixtures:
            with self.subTest(payload=payload[:320]):
                self.assertFalse(run_response(payload))
                self.assertFalse(self.win.export_action.isEnabled())
                self.assertFalse(self.win.bundle_action.isEnabled())
                self.assertIsNone(self.win.view.canvas.field)
        self.assertTrue(run_response(original))
        self.assertEqual(self.win.study_output, original)
        self.assertEqual(self.win.vtk.read_bytes(), field_path.read_bytes())

    def test_balanced_summary_must_match_staged_heat_generation(self):
        self.win.editor.fields["source"].setText("80")
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        original, accepted = self.win.study_output, self.win.vtk
        rows = dict(line.split() for line in original.decode("ascii").splitlines()[1:])
        self.assertAlmostEqual(float(rows["generated_W"]), 10.0)
        # Alter both sides of the reported balance by the same amount so it
        # still passes the signed identity and the VTK is unchanged.
        rows["generated_W"] = str(float(rows["generated_W"]) + 10.0)
        rows["fixed_out_W"] = str(float(rows["fixed_out_W"]) + 10.0)
        wrong = ("TOXAL_RESULT 1\n" + "".join(f"{k} {v}\n" for k, v in rows.items())).encode("ascii")

        class InconsistentSourceProcess(QProcess):
            def setProgram(self, _program):
                super().setProgram(sys.executable)

            def setArguments(self, arguments):
                super().setArguments([
                    "-c", "import shutil, sys; shutil.copyfile(sys.argv[1], sys.argv[2]); "
                    "sys.stdout.buffer.write(" + repr(wrong) + ")",
                    str(accepted), arguments[-1],
                ])

        with patch("toxal_desktop.app.QProcess", InconsistentSourceProcess):
            self.assertFalse(self.wait_for_study(self.win.start_solve))
        self.assertIn("staged heat generation", self.win.statusBar().currentMessage())
        self.assertEqual(self.win.vtk, accepted)
        self.assertEqual(self.win.study_output, original)
        self.assertTrue(self.win.export_action.isEnabled())

    def test_box_summary_must_satisfy_staged_solver_settings(self):
        # A successful exit and a valid VTK must not hide an inconsistent CG report.
        options = self.win.editor.fields
        options["iterations"].setText("100")
        options["relative"].setText("1e-12")
        options["absolute"].setText("1e-15")
        self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
        original, previous = self.win.study_output, self.win.vtk
        records = dict(line.split() for line in original.decode("ascii").splitlines()[1:])
        self.assertLessEqual(int(records["iterations"]), 100)
        self.assertGreater(int(records["iterations"]), 0)
        fixture = self.directory / "convergence.vtk"
        fixture.write_bytes(previous.read_bytes())

        def modified(**values):
            result = records | values
            return ("TOXAL_RESULT 1\n" + "".join(f"{k} {v}\n" for k, v in result.items())).encode("ascii")

        def run_response(payload):
            class FieldAndSummaryProcess(QProcess):
                def setProgram(self, _program):
                    super().setProgram(sys.executable)

                def setArguments(self, arguments):
                    super().setArguments([
                        "-c", "import shutil, sys; shutil.copyfile(sys.argv[1], sys.argv[2]); "
                        "sys.stdout.buffer.write(" + repr(payload) + ")",
                        str(fixture), arguments[-1],
                    ])

            with patch("toxal_desktop.app.QProcess", FieldAndSummaryProcess):
                return self.wait_for_study(self.win.start_solve)

        for payload, diagnostic in (
                (modified(iterations=101), "iteration limit"),
                (modified(residual=float(records["initial_residual"])), "convergence tolerance"),
                (modified(iterations=0), "zero iterations"),
                (modified(initial_residual=0, residual=0), "initial residual")):
            with self.subTest(diagnostic=diagnostic):
                self.assertFalse(run_response(payload))
                self.assertEqual(self.win.vtk, previous)
                self.assertEqual(self.win.study_output, original)
                self.assertTrue(self.win.export_action.isEnabled())
                self.assertIn(diagnostic, self.win.console.toPlainText())
        self.assertTrue(run_response(original))
        self.assertEqual(self.win.study_output, original)

        # A native early exit is valid when the initial guess meets the absolute tolerance.
        options["absolute"].setText("1e9")
        self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
        summary = dict(line.split() for line in self.win.study_output.decode("ascii").splitlines()[1:])
        self.assertEqual(int(summary["iterations"]), 0)
        self.assertEqual(float(summary["residual"]), float(summary["initial_residual"]))

    def test_structured_field_must_match_box_coordinates(self):
        self.win.editor.fields["lx"].setText("0.137")
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        summary = self.win.study_output
        records = self.win.vtk.read_text(encoding="ascii").splitlines()
        point_start = next(i + 1 for i, line in enumerate(records) if line.startswith("POINTS "))
        point_end = next(i for i, line in enumerate(records) if line.startswith("CELLS "))
        fixture = self.directory / "response.vtk"

        class FieldAndSummaryProcess(QProcess):
            def setProgram(self, _program):
                super().setProgram(sys.executable)

            def setArguments(self, arguments):
                super().setArguments([
                    "-c", "import shutil, sys; shutil.copyfile(sys.argv[1], sys.argv[2]); "
                    "sys.stdout.buffer.write(" + repr(summary) + ")",
                    str(fixture), arguments[-1],
                ])

        for name, transform in (
            ("translated", lambda x: x + 0.01),
            ("scaled", lambda x: x * 1.25),
            ("warped interior", lambda x: x + 0.001 if 0.04 < x < 0.06 else x),
            ("original", lambda x: x),
        ):
            with self.subTest(geometry=name):
                modified = records.copy()
                for i in range(point_start, point_end):
                    x, y, z = records[i].split()
                    modified[i] = f"{transform(float(x)):.17g} {y} {z}"
                fixture.write_text("\n".join(modified) + "\n", encoding="ascii")
                with patch("toxal_desktop.app.QProcess", FieldAndSummaryProcess):
                    self.assertEqual(self.wait_for_study(self.win.start_solve), name == "original")
                self.assertTrue(self.win.bundle_action.isEnabled())
                if name != "original":
                    self.assertIn("Showing the previous accepted study", self.win.statusBar().currentMessage())

    def test_structured_field_respects_prescribed_face_temperatures(self):
        self.win.editor.fields["nx"].setText("2")
        self.win.editor.fields["ny"].setText("2")
        self.win.editor.fields["nz"].setText("2")
        self.win.editor.set_boundary("xmin", "insulated")
        self.win.editor.set_boundary("xmax", "insulated")
        fixture = self.directory / "face-response.vtk"

        for normal, axis in enumerate("xyz"):
            self.win.editor.set_boundary(axis + "min", "temperature", "400")
            self.win.editor.set_boundary(axis + "max", "temperature", "320")
            self.assertTrue(self.wait_for_study(self.win.start_solve))
            summary, previous = self.win.study_output, self.win.vtk
            records = previous.read_text(encoding="ascii").splitlines()
            temperatures = records.index("LOOKUP_TABLE default") + 1

            class FieldAndSummaryProcess(QProcess):
                def setProgram(self, _program):
                    super().setProgram(sys.executable)

                def setArguments(self, arguments):
                    super().setArguments([
                        "-c", "import shutil, sys; shutil.copyfile(sys.argv[1], sys.argv[2]); "
                        "sys.stdout.buffer.write(" + repr(summary) + ")",
                        str(fixture), arguments[-1],
                    ])

            for high in (False, True):
                side = axis + ("max" if high else "min")
                with self.subTest(side=side):
                    index = [1, 1, 1]
                    index[normal] = 2 if high else 0
                    x, y, z = index
                    wrong = records.copy()
                    # Other nodes on the face still set the same global extremum.
                    wrong[temperatures + x + 3 * (y + 3 * z)] = "360"
                    fixture.write_text("\n".join(wrong) + "\n", encoding="ascii")
                    with patch("toxal_desktop.app.QProcess", FieldAndSummaryProcess):
                        self.assertFalse(self.wait_for_study(self.win.start_solve))
                    self.assertIn(side + " face", self.win.console.toPlainText())
                    self.assertEqual(self.win.vtk, previous)
                    self.assertTrue(self.win.export_action.isEnabled())
            self.win.editor.set_boundary(axis + "min", "insulated")
            self.win.editor.set_boundary(axis + "max", "insulated")

        # Shared edges with matching non-integer constraints are valid.
        self.win.editor.set_boundary("xmin", "temperature", "401.1234567890123")
        self.win.editor.set_boundary("ymin", "temperature", "401.1234567890123")
        self.assertTrue(self.wait_for_study(self.win.start_solve),
                        self.win.console.toPlainText())

    def test_save_as_requires_confirmation_for_collision_after_adding_suffix(self):
        current = self.directory / "current.toxal"
        self.assertTrue(self.win.save_to(current))
        current_content = current.read_bytes()
        self.win.editor.fields["project"].setText("replacement")
        requested = self.directory / "draft & copy"
        destination = requested.with_suffix(".toxal")
        destination.write_bytes(b"existing project")
        buttons = QMessageBox.StandardButton

        with patch.object(QFileDialog, "getSaveFileName", return_value=(str(requested), "")):
            with patch.object(QMessageBox, "question", return_value=buttons.No) as confirm:
                self.assertFalse(self.win.save_as())
                confirm.assert_called_once()
                self.assertIn("draft &amp; copy.toxal", confirm.call_args.args[2])
                self.assertEqual(confirm.call_args.args[-1], buttons.No)
            self.assertEqual(destination.read_bytes(), b"existing project")
            self.assertEqual(current.read_bytes(), current_content)
            self.assertEqual(self.win.path, current)
            self.assertTrue(self.win.dirty)
            self.assertFalse(requested.exists())

            with patch.object(QMessageBox, "question", return_value=buttons.Yes):
                self.assertTrue(self.win.save_as())

        self.assertEqual(self.win.path, destination)
        self.assertFalse(self.win.dirty)
        self.assertEqual(current.read_bytes(), current_content)
        self.assertTrue(self.win.open_path(destination))
        self.assertEqual(self.win.editor.fields["project"].text(), "replacement")

    def test_save_as_keeps_the_selected_project_suffix(self):
        destination = self.directory / "Wall.tOxAl"
        self.win.editor.fields["project"].setText("wall-copy")
        with (patch.object(QFileDialog, "getSaveFileName", return_value=(str(destination), "")),
              patch.object(QMessageBox, "question") as unnecessary_prompt):
            self.assertTrue(self.win.save_as())
            unnecessary_prompt.assert_not_called()
        self.assertEqual(self.win.path, destination)
        self.assertTrue(destination.is_file())
        self.assertFalse(destination.with_name(destination.name + ".toxal").exists())
        self.assertTrue(self.win.open_path(destination))
        self.assertEqual(self.win.editor.fields["project"].text(), "wall-copy")

    def test_cancelling_open_picker_never_prompts_to_save(self):
        current = self.directory / "current.toxal"
        self.assertTrue(self.win.save_to(current))
        original = current.read_bytes()
        self.win.editor.fields["project"].setText("unsaved-wall")
        with (patch.object(QFileDialog, "getOpenFileName", return_value=("", "")) as picker,
              patch.object(QMessageBox, "question", return_value=QMessageBox.StandardButton.Save) as prompt):
            self.click_action(self.win.open_action)

        picker.assert_called_once()
        prompt.assert_not_called()
        self.assertEqual(current.read_bytes(), original)
        self.assertEqual(self.win.path, current)
        self.assertTrue(self.win.dirty)
        self.assertEqual(self.win.editor.fields["project"].text(), "unsaved-wall")

    def test_open_selection_respects_save_discard_and_cancel(self):
        current = self.directory / "current.toxal"
        incoming = self.directory / "incoming.toxal"
        editor = self.win.editor
        editor.fields["project"].setText("incoming-wall")
        self.assertTrue(self.win.save_to(incoming))
        editor.fields["project"].setText("saved-wall")
        self.assertTrue(self.win.save_to(current))
        original = current.read_bytes()
        buttons = QMessageBox.StandardButton

        for choice in (buttons.Cancel, buttons.Discard, buttons.Save):
            with self.subTest(choice=choice):
                self.assertTrue(self.win.open_path(current))
                editor.fields["project"].setText("unsaved-wall")
                calls = []
                def pick(*_):
                    calls.append("pick")
                    return str(incoming), ""
                def confirm(*_):
                    calls.append("confirm")
                    return choice
                with (patch.object(QFileDialog, "getOpenFileName", side_effect=pick),
                      patch.object(QMessageBox, "question", side_effect=confirm)):
                    self.click_action(self.win.open_action)
                self.assertEqual(calls, ["pick", "confirm"])
                if choice == buttons.Cancel:
                    self.assertEqual(self.win.path, current)
                    self.assertTrue(self.win.dirty)
                    self.assertEqual(editor.fields["project"].text(), "unsaved-wall")
                else:
                    self.assertEqual(self.win.path, incoming)
                    self.assertFalse(self.win.dirty)
                    self.assertEqual(editor.fields["project"].text(), "incoming-wall")
                if choice == buttons.Save:
                    self.assertTrue(self.win.open_path(current))
                    self.assertEqual(editor.fields["project"].text(), "unsaved-wall")
                else:
                    self.assertEqual(current.read_bytes(), original)

    def test_external_project_change_cannot_be_overwritten_by_save(self):
        current = self.directory / "current.toxal"
        editor = self.win.editor
        editor.fields["project"].setText("original-wall")
        self.assertTrue(self.win.save_to(current))
        original = current.read_bytes()
        self.assertTrue(self.win.open_path(current))
        editor.fields["project"].setText("local-wall")
        external = original.replace(b"original-wall", b"external-wall")
        self.assertNotEqual(external, original)
        current.write_bytes(external)

        self.click_action(self.win.save_action)
        self.assertEqual(current.read_bytes(), external)
        self.assertTrue(self.win.dirty)
        self.assertEqual(self.win.path, current)
        self.assertIn("Save as", self.win.statusBar().currentMessage())

        copy = self.directory / "local-copy.toxal"
        with patch.object(QFileDialog, "getSaveFileName", return_value=(str(copy), "")):
            self.assertTrue(self.win.save_as())
        self.assertEqual(current.read_bytes(), external)
        self.assertTrue(self.win.open_path(copy))
        self.assertEqual(editor.fields["project"].text(), "local-wall")
        for name in ("second-save", "third-save"):
            editor.fields["project"].setText(name)
            self.assertTrue(self.win.save())
            self.assertIn(name.encode("ascii"), copy.read_bytes())
            self.assertFalse(self.win.dirty)

    def test_deleted_project_stays_deleted_until_save_as(self):
        current = self.directory / "deleted.toxal"
        self.assertTrue(self.win.save_to(current))
        self.win.editor.fields["project"].setText("unsaved-wall")
        current.unlink()
        self.assertFalse(self.win.save())
        self.assertFalse(current.exists())
        self.assertTrue(self.win.dirty)
        self.assertEqual(self.win.path, current)
        self.assertIn("Save as", self.win.statusBar().currentMessage())

    def test_project_changed_during_open_keeps_current_editor(self):
        current = self.directory / "current.toxal"
        incoming = self.directory / "incoming.toxal"
        editor = self.win.editor
        editor.fields["project"].setText("incoming-wall")
        self.assertTrue(self.win.save_to(incoming))
        editor.fields["project"].setText("current-wall")
        self.assertTrue(self.win.save_to(current))
        invoke = self.win._invoke

        def replace_after_show(*args):
            canonical = invoke(*args)
            incoming.write_bytes(incoming.read_bytes().replace(b"incoming-wall", b"external-wall"))
            return canonical

        with patch.object(self.win, "_invoke", side_effect=replace_after_show):
            self.assertFalse(self.win.open_path(incoming))
        self.assertEqual(self.win.path, current)
        self.assertEqual(editor.fields["project"].text(), "current-wall")
        self.assertIn("changed while opening", self.win.statusBar().currentMessage())
        self.assertTrue(self.win.open_path(incoming))
        self.assertEqual(editor.fields["project"].text(), "external-wall")

    def test_box_open_parses_the_bytes_it_fingerprinted(self):
        incoming = self.directory / "incoming.toxal"
        editor = self.win.editor
        editor.fields["project"].setText("incoming-wall")
        self.assertTrue(self.win.save_to(incoming))
        original = incoming.read_bytes()
        temporary = original.replace(b"incoming-wall", b"temporary-wall")
        self.assertNotEqual(original, temporary)
        invoke = self.win._invoke

        def refreshed_while_runner_reads(*args):
            self.assertEqual(args[0], "show")
            incoming.write_bytes(temporary)
            try:
                return invoke(*args)
            finally:
                incoming.write_bytes(original)

        with patch.object(self.win, "_invoke", side_effect=refreshed_while_runner_reads):
            self.assertTrue(self.win.open_path(incoming))
        self.assertEqual(self.win.path, incoming)
        self.assertEqual(editor.fields["project"].text(), "incoming-wall")
        self.assertEqual(incoming.read_bytes(), original)
        self.assertEqual(self.win.project_fingerprint, hashlib.sha256(original).digest())

    def test_box_open_checks_project_size_before_launching_runner(self):
        current = self.directory / "current.toxal"
        self.assertTrue(self.win.save_to(current))
        good = current.read_bytes()
        incoming = self.directory / "size-limit.toxal"
        exact_limit = good + b"#" + b" " * (65536 - len(good) - 2) + b"\n"
        self.assertEqual(len(exact_limit), 65536)
        incoming.write_bytes(exact_limit)
        self.assertTrue(self.win.open_path(incoming))
        self.assertTrue(self.win.open_path(current))
        incoming.write_bytes(exact_limit + b"\n")

        with patch.object(self.win, "_invoke", wraps=self.win._invoke) as invoke:
            self.assertFalse(self.win.open_path(incoming))
            invoke.assert_not_called()
        self.assertEqual(self.win.path, current)
        self.assertIn("64 KiB", self.win.statusBar().currentMessage())

    def test_box_invalid_setting_reveals_the_field_in_save_and_solve(self):
        editor = self.win.editor
        geometry = editor.fields["lx"]
        geometry.setText("0.5 m")
        destination = self.directory / "not-saved.toxal"
        self.assertFalse(self.win.save_to(destination))
        self.assertFalse(destination.exists())
        self.assertEqual(editor.tree.currentItem().text(0), "Geometry")
        self.assertTrue(geometry.hasFocus())
        self.assertEqual(geometry.selectedText(), "0.5 m")
        self.assertIn("Length X (m)", self.win.statusBar().currentMessage())

        geometry.setText("0.5")
        editor.set_boundary("xmax", "convection", "12", "")
        self.win.start_solve()
        self.assertIsNone(self.win.job)
        self.assertEqual(editor.tree.currentItem().text(0), "Boundaries")
        self.assertTrue(editor.sides["xmax"][2].hasFocus())
        self.assertIn("xmax ambient temperature", self.win.statusBar().currentMessage())
        editor.sides["xmax"][2].setText("300")
        self.assertTrue(self.wait_for_study(self.win.start_solve))

    def test_invalid_save_solve_and_open_preserve_project(self):
        path = self.directory / "saved.toxal"
        self.assertTrue(self.win.save_to(path))
        expected = path.read_bytes()
        self.win.editor.fields["k"].setText("-1")
        self.assertFalse(self.win.save_to(path))
        self.assertEqual(expected, path.read_bytes())
        self.assertFalse(self.wait_for_study(self.win.start_solve))
        self.assertIn("conductivity", self.win.console.toPlainText().lower())
        self.assertFalse(self.win.export_action.isEnabled())
        damaged = self.directory / "damaged.toxal"
        damaged.write_text("TOXAL_PROJECT 9000\n", encoding="ascii")
        self.assertFalse(self.win.open_path(damaged))
        self.assertEqual(self.win.editor.fields["k"].text(), "-1")
        self.assertEqual(self.win.path, path)

    def test_malformed_show_boundary_does_not_replace_current_project(self):
        current = self.directory / "current.toxal"
        incoming = self.directory / "incoming.toxal"
        editor = self.win.editor
        editor.fields["project"].setText("current-wall")
        self.assertTrue(self.win.save_to(current))
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        accepted = self.win.view.canvas.field
        output = self.win.study_output
        before = editor.text()
        # Use real canonical output, then simulate a successful runner giving a
        # malformed response for a different (non-current) project.
        incoming.write_bytes(current.read_bytes())
        canonical = self.win._invoke("show", current).replace("project current-wall", "project incoming-wall")
        boundary = next(line for line in canonical.splitlines() if " xmax convection " in line)
        for record in ("boundary", boundary + " extra",
                       boundary.replace("convection", "unknown"),
                       boundary.replace("xmax", "xcenter"),
                       boundary.replace("xmax", "xmin")):
            with self.subTest(record=record), patch.object(
                self.win, "_invoke", return_value=canonical.replace(boundary, record)
            ):
                self.assertFalse(self.win.open_path(incoming))
                self.assertIn("boundary record", self.win.console.toPlainText())
                self.assertEqual(editor.text(), before)
                self.assertEqual(self.win.path, current)
                self.assertFalse(self.win.dirty)
                self.assertIs(self.win.view.canvas.field, accepted)
                self.assertIs(self.win.study_output, output)
                self.assertTrue(self.win.export_action.isEnabled())

    def test_open_rejects_inconsistent_core_records_before_replacing_study(self):
        current = self.directory / "current.toxal"
        incoming = self.directory / "incoming.toxal"
        editor = self.win.editor
        editor.fields["project"].setText("current-wall")
        self.assertTrue(self.win.save_to(current))
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        before = editor.text()
        field = self.win.view.canvas.field
        result = self.win.study_output
        incoming.write_bytes(current.read_bytes())
        native = self.win._invoke("show", current).replace("project current-wall", "project incoming-wall")
        for original, replacement in (
            ("geometry box box", "geometry box other"),
            ("mesh mesh box", "mesh mesh other"),
            ("study heat steady_heat mesh solid", "study heat steady_heat wrong solid"),
            ("source heat", "source other"),
            ("solver heat cg jacobi", "solver heat unsupported jacobi"),
            ("solver heat cg jacobi", "solver heat cg unavailable"),
        ):
            with self.subTest(record=replacement):
                self.assertIn(original, native)
                with patch.object(self.win, "_invoke", return_value=native.replace(original, replacement)):
                    self.assertFalse(self.win.open_path(incoming))
                self.assertIn("record", self.win.console.toPlainText())
                self.assertEqual(self.win.path, current)
                self.assertEqual(editor.text(), before)
                self.assertFalse(self.win.dirty)
                self.assertIs(self.win.view.canvas.field, field)
                self.assertIs(self.win.study_output, result)
                self.assertTrue(self.win.export_action.isEnabled())

    def test_schema_two_anisotropic_editor_round_trip_and_solve(self):
        editor = self.win.editor
        editor.fields["project"].setText("anisotropic-wall")
        editor.fields["geometry"].setText("wall")
        editor.fields["lx"].setText("0.5")
        editor.fields["ly"].setText("0.25")
        editor.fields["lz"].setText("0.125")
        editor.fields["mesh"].setText("tets")
        editor.fields["nx"].setText("6")
        editor.fields["ny"].setText("2")
        editor.fields["nz"].setText("1")
        editor.fields["material"].setText("benchmark-solid")
        editor.fields["study"].setText("steady")
        editor.fields["source"].setText("0")
        editor.material_mode.setCurrentIndex(editor.material_mode.findData("anisotropic"))
        for key, value in {"kxx": "2", "kyy": "3", "kzz": "4",
                           "kxy": "0.25", "kxz": "-0.15", "kyz": "0.10"}.items():
            editor.fields[key].setText(value)
        editor.set_boundary("xmin", "temperature", "400")
        editor.set_boundary("xmax", "convection", "12", "300")
        editor.set_boundary("ymin", "outward_flux", "-37.5")
        editor.set_boundary("ymax", "outward_flux", "37.5")
        editor.set_boundary("zmin", "outward_flux", "22.5")
        editor.set_boundary("zmax", "outward_flux", "-22.5")

        project = self.directory / "anisotropic.toxal"
        self.assertTrue(self.win.save_to(project), self.win.console.toPlainText())
        saved = project.read_text(encoding="ascii")
        self.assertTrue(saved.startswith("TOXAL_PROJECT 2\n"))
        material = next(line.split() for line in saved.splitlines()
                        if line.startswith("material "))
        self.assertEqual(material[:3], ["material", "benchmark-solid", "anisotropic"])
        self.assertEqual(len(material), 9)

        self.win.new_project()
        self.assertTrue(self.win.open_path(project), self.win.console.toPlainText())
        self.assertEqual(editor.material_mode.currentData(), "anisotropic")
        for key, value in {"kxx": 2.0, "kyy": 3.0, "kzz": 4.0,
                           "kxy": 0.25, "kxz": -0.15, "kyz": 0.10}.items():
            self.assertAlmostEqual(float(editor.fields[key].text()), value, delta=1e-14)

        self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
        self.assertIn("Convective power 9.375 W", self.win.summary.text())
        field = self.win.view.canvas.field
        self.assertEqual(len(field.values), 42)
        self.assertAlmostEqual(min(field.values), 325.0, delta=2e-8)
        self.assertAlmostEqual(max(field.values), 400.0, delta=2e-8)

    def test_cancel_close_keeps_running_unsaved_solve(self):
        self.win.editor.fields["lx"].setText("0.137")
        buttons = QMessageBox.StandardButton

        class SlowProcess(QProcess):
            def setProgram(self, _program):
                super().setProgram(sys.executable)

            def setArguments(self, _arguments):
                super().setArguments(["-c", "import time; time.sleep(30)"])

        with patch("toxal_desktop.app.QProcess", SlowProcess):
            self.click_action(self.win.run_action)
            running = self.win.job
            self.assertTrue(running.waitForStarted(5000))
            pending = self.win.pending_study.project
            for choice in (buttons.Cancel, buttons.Save):
                # The Save path also declines closure if its file picker is cancelled.
                with (patch.object(QMessageBox, "question", return_value=choice),
                      patch.object(QFileDialog, "getSaveFileName", return_value=("", ""))):
                    self.assertFalse(self.win.close())
                self.assertIs(self.win.job, running)
                self.assertFalse(self.win.cancelled)
                self.assertEqual(running.state(), QProcess.ProcessState.Running)
                self.assertTrue(pending.is_file())
                self.assertTrue(self.win.dirty)

            with patch.object(QMessageBox, "question", return_value=buttons.Discard):
                self.assertTrue(self.win.close())
            self.assertIsNone(self.win.job)
            self.assertFalse(pending.exists())

    def test_cancel_then_solve_a_new_snapshot(self):
        for key in ("nx", "ny", "nz"):
            self.win.editor.fields[key].setText("32")

        def start_and_cancel():
            self.win.start_solve()
            self.assertTrue(self.win.job.waitForStarted(5000))
            self.assertFalse(self.win.editor.isEnabled())
            self.click_action(self.win.cancel_action)

        self.assertFalse(self.wait_for_study(start_and_cancel))
        self.assertEqual(self.win.statusBar().currentMessage(), "Solve cancelled")
        self.assertFalse(self.win.export_action.isEnabled())
        self.assertFalse(self.win.bundle_action.isEnabled())
        for key in ("nx", "ny", "nz"):
            self.win.editor.fields[key].setText("2")
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        self.assertEqual(len(self.win.view.canvas.field.values), 27)

    def test_missing_solver_and_damaged_result_are_reported(self):
        self.win.runner = str(self.directory / "absent-solver")
        with patch.object(QFileDialog, "getOpenFileName", return_value=("", "")) as picker:
            self.click_action(self.win.run_action)
            picker.assert_called_once()
        self.assertIsNone(self.win.job)
        self.assertIn("unavailable", self.win.console.toPlainText())
        self.assertTrue(self.win.run_action.isEnabled())
        self.win.runner = RUNNER
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        corrupted = self.directory / "truncated.vtk"
        corrupted.write_bytes(self.win.vtk.read_bytes()[:150])
        with self.assertRaises(ValueError):
            NodalField.read(corrupted, (8, 3, 2))

        records = self.win.vtk.read_text(encoding="ascii").splitlines()
        cells = 6 * 8 * 3 * 2
        first_cell = records.index(f"CELLS {cells} {5 * cells}") + 1
        for name, bad_record in (
            ("duplicate-node", "4 0 0 1 2"),
            ("out-of-range-node", "4 0 1 2 108"),
            ("nonlocal-tetrahedron", "4 0 1 2 107"),
            # Four corners with x+y=1 are coplanar but span the cell in x, y and z.
            ("invalid-local-tetrahedron", "4 1 9 37 45"),
        ):
            damaged_records = records.copy()
            damaged_records[first_cell] = bad_record
            damaged = self.directory / f"{name}.vtk"
            damaged.write_text("\n".join(damaged_records) + "\n", encoding="ascii")
            with self.subTest(connectivity=name), self.assertRaises(ValueError):
                NodalField.read(damaged, (8, 3, 2))

        duplicate_records = records.copy()
        duplicate_records[first_cell + 1] = duplicate_records[first_cell]
        duplicate = self.directory / "duplicate-tetrahedron.vtk"
        duplicate.write_text("\n".join(duplicate_records) + "\n", encoding="ascii")
        with self.assertRaisesRegex(ValueError, "Duplicate tetrahedron"):
            NodalField.read(duplicate, (8, 3, 2))

    def test_round_trip_all_settings_and_boundary_types(self):
        editor = self.win.editor
        for name, value in {"mesh": "mesh-two", "geometry": "new-box", "material": "sample",
                            "study": "run-two", "lx": "0.3", "nz": "3", "source": "0.125"}.items():
            editor.fields[name].setText(value)
        editor.set_boundary("ymin", "outward_flux", "-12.5")
        editor.set_boundary("zmax", "convection", "2", "290.25")
        editor.preconditioner.setCurrentText("ic0")
        path = self.directory / "settings.toxal"
        self.assertTrue(self.win.save_to(path))
        original = path.read_bytes()
        self.win.new_project()
        self.assertTrue(self.win.open_path(path))
        self.assertEqual(editor.sides["ymin"][0].currentData(), "outward_flux")
        self.assertEqual(editor.sides["zmax"][2].text(), "290.25")
        self.assertEqual(editor.preconditioner.currentText(), "ic0")
        self.assertTrue(self.win.save_to(path))
        self.assertEqual(path.read_bytes(), original)
        self.assertTrue(self.wait_for_study(self.win.start_solve))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python test_desktop.py INSTALLED_SOLVER_BIN_DIR")
    name = "toxal-run.exe" if os.name == "nt" else "toxal-run"
    RUNNER = str((Path(sys.argv.pop(1)) / name).resolve(strict=True))
    unittest.main(verbosity=2)
