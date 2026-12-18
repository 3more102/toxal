"""Exercise the installed Qt desktop through real widgets and the installed solver."""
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
            ("wrong type", contents.replace("CELL_TYPES 12\n10"…20554 tokens truncated…rprint check.
            with tempfile.TemporaryDirectory(prefix="open-", dir=self.workspace.name) as work:
                staged = Path(work) / "project.toxal"
                staged.write_bytes(payload)
                canonical = self._invoke("show", staged)
            if self._project_fingerprint(path) != fingerprint:
                raise ValueError("Project file changed while opening. Try again.")
            self.loading = True
            self.editor.load_canonical(canonical)
        except (ValueError, IndexError, OSError, subprocess.TimeoutExpired) as error:
            self._error(error)
            return False
        finally:
            self.loading = False
        self.path = path
        self.project_fingerprint = fingerprint
        self.dirty = False
        self._clear_result()
        self.console.clear()
        self._controls()
        self.statusBar().showMessage("Opened project")
        return True

    def save(self):
        return self.save_to(self.path) if self.path else self.save_as()

    def save_as(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save thermal project", str(self.path or "untitled.toxal"),
                                               "TOXAL projects (*.toxal)")
        destination = self._dialog_destination(path, ".toxal", operation="save")
        return destination is not None and self.save_to(destination)

    def save_to(self, path):
        if not self._runner_ready():
            return False
        try:
            # Detect edits made before Save; this check is not a filesystem lock.
            if self.path is not None and path.resolve() == self.path.resolve():
                try:
                    current = self._project_fingerprint(path)
                except (FileNotFoundError, ValueError):
                    current = None
                if current is None or current != self.project_fingerprint:
                    raise ValueError("Project file changed or was removed on disk. "
                                     "Use Save as to keep your edits in a new file.")
            self.snapshot.write_text(self.editor.text(focus_error=True), encoding="ascii")
            self._invoke("save-as", self.snapshot, path)
            fingerprint = self._project_fingerprint(path)
        except (ValueError, OSError, subprocess.TimeoutExpired) as error:
            self._error(error)
            return False
        self.path = path
        self.project_fingerprint = fingerprint
        self.dirty = False
        self._controls()
        self.statusBar().showMessage("Saved project")
        return True

    def _show_solve_failure(self):
        if self.study_output is not None:
            self.result_notice.show()
            status = self.statusBar().currentMessage().rstrip(".")
            self.statusBar().showMessage(f"{status}. Showing the previous accepted study.")

    def start_solve(self):
        if self.job is not None or not self._runner_ready():
            return
        self.console.clear()
        workspace = None
        try:
            serialized = self.editor.text(focus_error=True).encode("ascii")
            geometry = tuple(self.editor.fields[key].text().strip()
                             for key in ("nx", "ny", "nz", "lx", "ly", "lz"))
            workspace = tempfile.TemporaryDirectory(prefix="study-", dir=self.workspace.name)
            job_path = Path(workspace.name)
            project = job_path / "project.toxal"
            vtk = job_path / "solution.vtk"
            project.write_bytes(serialized)
            digest = {"bytes": len(serialized), "sha256": hashlib.sha256(serialized).hexdigest()}
            fixed_temperatures = tuple(
                (side, value.text().strip())
                for side, (condition, value, _) in self.editor.sides.items()
                if condition.currentData() == "temperature"
            )
            self.pending_study = PendingBoxStudy(
                workspace, project, vtk, geometry, fixed_temperatures, digest)
        except (OSError, ValueError) as error:
            if workspace is not None:
                workspace.cleanup()
            self._error(error)
            self._show_solve_failure()
            self._controls()
            return
        self._start_job(["solve", str(project), "--vtk", str(vtk)],
                        "Solving stationary heat conduction…")

    def convert_step_dialog(self):
        if self.job is not None or not self._runner_ready():
            return
        path, _ = QFileDialog.getOpenFileName(self, "Convert a STEP solid", "",
                                             "STEP solids (*.step *.stp)")
        if not path:
            return
        gmsh, _ = QFileDialog.getOpenFileName(
            self, "Select the trusted installed Gmsh executable", shutil.which("gmsh") or "")
        if not gmsh:
            self.statusBar().showMessage("STEP conversion needs a separately installed Gmsh.")
            return
        dialog = StepStudyDialog(self, self.runner, gmsh, Path(path), self._atomic_export)
        try:
            dialog.exec()
        finally:
            dialog.deleteLater()

    def mesh_solve_dialog(self):
        if self.job is not None or not self._runner_ready():
            return
        path, _ = QFileDialog.getOpenFileName(self, "Solve imported Gmsh mesh", "", "Gmsh meshes (*.msh)")
        if path:
            dialog = MeshStudyDialog(self, self.runner, Path(path), self._atomic_export)
            try:
                dialog.exec()
            finally:
                dialog.deleteLater()

    def inspect_mesh_dialog(self):
        path, _ = QFileDialog.getOpenFileName(self, "Inspect Gmsh mesh", "", "Gmsh meshes (*.msh)")
        if path:
            self.inspect_mesh(Path(path))

    def inspect_mesh(self, path):
        if self.job is not None or not self._runner_ready():
            return
        self.mesh_details.clear()
        self.mesh_details.hide()
        self.mesh_path = path
        self._start_job(["inspect-mesh", str(path)], "Inspecting Gmsh mesh…")

    def _start_job(self, arguments, status):
        self.cancelled = False
        job = QProcess(self)
        self.job = job
        job.setProgram(self.runner)
        job.setArguments(arguments)
        job.finished.connect(self._finished)
        job.errorOccurred.connect(self._process_error)
        self._controls()
        self.statusBar().showMessage(status)
        job.start()

    def cancel(self):
        if self.job is not None:
            self.cancelled = True
            self._controls()
            self.statusBar().showMessage("Cancelling inspection…" if self.mesh_path else "Cancelling solve…")
            self.job.kill()

    def _process_error(self, error):
        if error == QProcess.ProcessError.FailedToStart and self.job is not None:
            self._error(self.job.errorString())
            self._release_job(False)

    def _finished(self, code, exit_status):
        if self.job is None:
            return
        ok = False
        try:
            if self.cancelled:
                self.statusBar().showMessage("Inspection cancelled" if self.mesh_path else "Solve cancelled")
            elif code != 0 or exit_status != QProcess.ExitStatus.NormalExit:
                diagnostic = bytes(self.job.readAllStandardError()).decode("utf-8", "replace").strip()
                raise ValueError(diagnostic or f"Solver exited with code {code}.")
            elif self.mesh_path is not None:
                metadata = MeshInspection.read(bytes(self.job.readAllStandardOutput()))
                self.mesh_details.setPlainText(metadata.describe(self.mesh_path.name))
                self.mesh_details.show()
                self.statusBar().showMessage("Mesh inspection complete")
                ok = True
            else:
                accepted_output = bytes(self.job.readAllStandardOutput())
                output, data = _structured_result(accepted_output)
                if (data["project"] != self.editor.fields["project"].text().strip() or
                        data["study"] != self.editor.fields["study"].text().strip()):
                    raise ValueError("Result belongs to a different project or study.")
                pending = self.pending_study
                if pending is None:
                    raise ValueError("The staged structured study is no longer active.")
                # A result may only replace the one associated with the same current input.
                current_digest = hashlib.sha256(self.editor.text().encode("ascii")).hexdigest()
                with pending.project.open("rb") as source:
                    staged_digest = hashlib.sha256(source.read(pending.input_digest["bytes"] + 1)).hexdigest()
                if current_digest != pending.input_digest["sha256"] or staged_digest != current_digest:
                    raise ValueError("The structured study input changed while solving.")
                divisions = tuple(map(int, pending.geometry[:3]))
                lengths = tuple(map(float, pending.geometry[3:]))
                if (data["nodes"] != math.prod(n + 1 for n in divisions)
                        or data["tetrahedra"] != 6 * math.prod(divisions)):
                    raise ValueError("Mesh counts disagree with the structured solver summary.")
                field = NodalField.read(pending.vtk, divisions)
                field.verify_box_axes(divisions, lengths)
                field.verify_fixed_temperatures(pending.fixed_temperatures)
                # Both native writers serialize the same doubles at round-trip precision.
                if (min(field.values), max(field.values)) != (data["min_K"], data["max_K"]):
                    raise ValueError("Temperature field disagrees with the structured solver summary.")
                summary = (
                    f"{data['nodes']} nodes · {data['tetrahedra']} tetrahedra · {data['iterations']} CG iterations\n"
                    f"Temperature {data['min_K']:.8g} – {data['max_K']:.8g} K\n"
                    f"Generated heat {data['generated_W']:.8g} W · "
                    f"Heat balance defect {data['balance_defect_W']:.4g} W\n"
                    f"Prescribed outward flux power {data['neumann_out_W']:.8g} W · "
                    f"Convective power {data['convection_out_W']:.8g} W · "
                    f"Fixed-temperature power {data['fixed_out_W']:.8g} W\n"
                    "Outward power is positive; negative surface power enters the box."
                )
                # Adopt the new workspace only after its response and field agree.
                if self.study_workspace is not None:
                    self.study_workspace.cleanup()
                self.study_workspace = pending.workspace
                self.study_project = pending.project
                self.vtk = pending.vtk
                self.study_input_digest = pending.input_digest
                self.pending_study = None
                self.view.set_field(field)
                self.study_output = accepted_output
                self.study_field_digest = field.source_digest
                self.summary.setText(summary)
                self.result_notice.hide()
                self.console.setPlainText("\n".join(output))
                self.statusBar().showMessage("Study complete")
                ok = True
        except (OSError, ValueError, KeyError, IndexError) as error:
            self._error(error)
        self._release_job(ok)

    def _release_job(self, ok):
        self.job.deleteLater()
        self.job = None
        inspecting = self.mesh_path is not None
        self.mesh_path = None
        if self.pending_study is not None:
            self.pending_study.workspace.cleanup()
            self.pending_study = None
        if not ok and not inspecting:
            self._show_solve_failure()
        self._controls()
        (self.mesh_inspection_finished if inspecting else self.study_finished).emit(ok)

    def _dialog_destination(self, selection, extension, *, operation="export"):
        if not selection:
            return None
        if selection.lower().endswith(extension):
            return Path(selection)
        path = Path(selection + extension)
        try:
            exists = not path.is_symlink() and path.is_file()
        except OSError as error:
            if operation == "save":
                self._error(f"Could not save {path.name}: {error}")
            else:
                self._export_error(path, error)
            return None
        if exists:
            # The file picker confirmed the selected name, not one with an
            # extension appended by the application.
            buttons = QMessageBox.StandardButton
            choice = QMessageBox.question(
                self, "Replace project?" if operation == "save" else "Replace exported file?",
                f"<p>After adding {extension}, this {operation} would replace <b>{escape(path.name)}</b>. "
                "Replace that file?</p>",
                buttons.Yes | buttons.No, buttons.No,
            )
            if choice != buttons.Yes:
                return None
        return path

    def _export_error(self, path, error):
        self._error(f"Could not export {path.name}: {error}")

    def copy_study_summary(self):
        if not self.copy_summary_action.isEnabled():
            return
        project = self.editor.fields["project"].text().strip()
        study = self.editor.fields["study"].text().strip()
        summary = f"Project: {project}\nStudy: {study}\n{self.summary.text()}"
        if not self.result_notice.isHidden():
            summary += "\n" + self.result_notice.text()
        QApplication.clipboard().setText(summary)
        self.statusBar().showMessage("Copied study summary")

    def export_dialog(self):
        if not self.export_action.isEnabled():
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export result", "temperature.vtk", "VTK result (*.vtk)")
        destination = self._dialog_destination(path, ".vtk")
        if destination is not None:
            self.export_to(destination)

    def export_slice_dialog(self):
        if not self.slice_export_action.isEnabled():
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export visible thermal slice", "temperature-slice.csv", "CSV table (*.csv)"
        )
        destination = self._dialog_destination(path, ".csv")
        if destination is not None:
            self.export_slice_to(destination)

    def export_slice_to(self, path):
        if not self.slice_export_action.isEnabled():
            return False
        canvas = self.view.canvas
        try:
            self._check_export_destination(path)
            with tempfile.TemporaryDirectory(prefix="slice-", dir=self.workspace.name) as staging:
                pending = Path(staging) / "slice.csv"
                with pending.open("w", encoding="ascii", newline="") as stream:
                    writer = csv.writer(stream, lineterminator="\n")
                    writer.writerow(("x_m", "y_m", "z_m", "temperature_K"))
                    writer.writerows(canvas.field.slice_samples(canvas.normal, canvas.level))
                self._atomic_export(pending, path)
        except (ValueError, OSError) as error:
            self._export_error(path, error)
            return False
        self.statusBar().showMessage("Exported visible temperature slice")
        return True

    def _check_export_destination(self, path):
        if not path.parent.is_dir():
            raise OSError("Destination folder is unavailable. Choose an existing, writable folder and try again.")
        if path.is_symlink() or (path.exists() and not path.is_file()):
            raise ValueError("Result destination must be a regular file.")
        for original in (self.path, self.study_project, self.vtk):
            if original and original.exists() and path.exists() and path.samefile(original):
                raise ValueError("Result destination is an input project or the accepted result.")

    @staticmethod
    def _atomic_export(source, path, *, expected=None):
        target = QSaveFile(str(path))
        if not target.open(QIODevice.OpenModeFlag.WriteOnly):
            raise OSError(target.errorString())
        try:
            digest = hashlib.sha256() if expected is not None else None
            transferred = 0
            with source.open("rb") as stream:
                while chunk := stream.read(65536):
                    if digest is not None:
                        transferred += len(chunk)
                        if transferred > expected["bytes"]:
                            raise ValueError("VTK differs from the accepted field.")
                        digest.update(chunk)
                    if target.write(chunk) != len(chunk):
                        raise OSError(target.errorString())
            if digest is not None and (transferred != expected["bytes"] or
                                      digest.hexdigest() != expected["sha256"]):
                raise ValueError("VTK differs from the accepted field.")
            if not target.commit():
                raise OSError(target.errorString())
        except BaseException:
            if target.isOpen():
                target.cancelWriting()
            raise

    def export_to(self, path):
        if not self.export_action.isEnabled():
            return False
        try:
            self._check_export_destination(path)
            self._atomic_export(self.vtk, path, expected=self.study_field_digest)
        except (ValueError, OSError) as error:
            self._export_error(path, error)
            return False
        self.statusBar().showMessage("Exported VTK result")
        return True

    def restore_bundle_dialog(self):
        if not self.restore_action.isEnabled():
            return
        archive, _ = QFileDialog.getOpenFileName(
            self, "Select stationary box study ZIP", "", "Toxal study bundle (*.zip)")
        if not archive:
            return
        selection, _ = QFileDialog.getSaveFileName(
            self, "Restore as a new project", str(Path(archive).with_suffix(".toxal")),
            "TOXAL projects (*.toxal)", options=QFileDialog.Option.DontConfirmOverwrite)
        if not selection:
            return
        target = Path(selection if selection.lower().endswith(".toxal") else selection + ".toxal")
        try:
            restore_project(archive, target)
        except (BadZipFile, CompressionError, OSError, RuntimeError, ValueError) as error:
            self._error(f"Could not restore {target.name}: {error}")
            return
        self.statusBar().showMessage(f"Restored project {target.name}. Use File → Open to edit it.")

    def export_bundle_dialog(self):
        if not self.bundle_action.isEnabled():
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export study bundle", "study.zip", "Toxal study bundle (*.zip)"
        )
        destination = self._dialog_destination(path, ".zip")
        if destination is not None:
            self.export_bundle_to(destination)

    def export_bundle_to(self, path):
        if not self.bundle_action.isEnabled():
            return False
        try:
            self._check_export_destination(path)
            with tempfile.TemporaryDirectory(prefix="archive-", dir=self.workspace.name) as staging:
                archive = Path(staging) / "study.zip"
                write_study_bundle(
                    archive, self.study_project, self.vtk, self.study_output,
                    expected={"project.toxal": self.study_input_digest,
                              "solution.vtk": self.study_field_digest},
                )
                self._atomic_export(archive, path)
        except (ValueError, OSError) as error:
            self._export_error(path, error)
            return False
        self.statusBar().showMessage("Exported reproducible study bundle")
        return True

    def closeEvent(self, event):
        # Cancelling the unsaved-project dialog (or its Save as picker)
        # means the window stays open. Do not stop its running study.
        if not self._discard_or_save():
            event.ignore()
            return
        if self.job is not None:
            job = self.job
            self.cancel()
            job.waitForFinished(3000)
            if self.job is not None:
                event.ignore()
                return
        self._clear_result()
        self.workspace.cleanup()
        event.accept()


def configure_application(app):
    # Use a stable settings identity for installations under the current product name.
    app.setOrganizationName("TOXAL Multiphysics")
    app.setApplicationName("TOXAL Thermal")
    app.setApplicationDisplayName(DISPLAY_NAME)


def launch(project, runner):
    app = QApplication(sys.argv[:1])
    configure_application(app)
    window = Window(runner)
    window.show()
    if project:
        window.open_path(project)
    return app.exec()


def main():
    # Retain the older callable for existing launch scripts.
    from .__main__ import main as cli_main

    return cli_main()


if __name__ == "__main__":
    sys.exit(main())
