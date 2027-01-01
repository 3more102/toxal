"""Exercise the installed Qt desktop through real widgets and the installed solver."""
from array import array
import csv
import hashlib
from itertools import combinations, permutations, product
import json
import math
import os
import re
import shutil
from pathlib import Path
import subprocess
import sys
import tempfile
from threading import Event
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from zipfile import ZipFile

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QCoreApplication, QEvent, QEventLoop, QPoint, QPointF, QProcess, QSettings, Qt, QTimer
from PySide6.QtGui import QColor, QImage, QWheelEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QFileDialog, QMessageBox, QToolBar

from toxal_desktop.app import (Window, _validate_box_field, _verify_box_convection_power,
                                configure_application, find_runner)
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



class BoxConvectionAudit(unittest.TestCase):
    def test_opposite_film_loads_remain_signed_and_cancel(self):
        axis = (0., .25, 1.)
        field = NodalField([axis, axis, (0., 1.)], array("d", (
            300 + x for _z in range(2) for _y in axis for x in axis
        )))
        films = (("zmin", "8", "300"), ("zmax", "8", "301"))
        _verify_box_convection_power(0.0, field, films)
        _verify_box_convection_power(4.0, field, films[:1])
        _verify_box_convection_power(-4.0, field, films[1:])
        with self.assertRaisesRegex(ValueError, "convective power"):
            _verify_box_convection_power(.01, field, films)

    def test_per_face_convection_retains_values_on_different_scales(self):
        field = NodalField([(0., 1.)] * 3, array("d", [300.] * 8))
        powers = dict(_verify_box_convection_power(1e200, field, (
            ("zmin", "1e200", "299"), ("zmax", "1e-200", "301"),
            ("ymax", "0", "500"),
        )))
        self.assertTrue(math.isclose(powers["zmin"], 1e200, rel_tol=1e-15))
        self.assertTrue(math.isclose(powers["zmax"], -1e-200, rel_tol=1e-15))
        self.assertEqual(powers["ymax"], 0.0)

    def test_box_free_unknown_count_matches_explicit_node_classification(self):
        from toxal_desktop.editor import box_free_node_count

        faces = tuple(f"{axis}{side}" for axis in "xyz" for side in ("min", "max"))
        for divisions in product(range(1, 4), repeat=3):
            node_faces = [
                {face for axis, coord in enumerate(node)
                 for face, side in ((faces[2*axis], 0), (faces[2*axis+1], divisions[axis]))
                 if coord == side}
                for node in product(*(range(n + 1) for n in divisions))
            ]
            for mask in range(64):
                fixed = {face for i, face in enumerate(faces) if mask & (1 << i)}
                expected = sum(not (node & fixed) for node in node_faces)
                self.assertEqual(box_free_node_count(divisions, fixed),
                                 expected, (divisions, mask))

    def test_convection_audit_honors_cancellation_before_and_during_integration(self):
        axis = tuple(i / 32 for i in range(33))
        field = NodalField([axis, axis, (0., 1.)], array("d", [300.] * (2 * len(axis)**2)))
        pending = SimpleNamespace(solver_settings=("300", "1e-10", "1e-12"),
                                  geometry=("32", "32", "1", "1", "1", "1"),
                                  fixed_temperatures=(), prescribed_fluxes=(),
                                  convection_films=(("zmax", "8", "300"),),
                                  source_density="0", vtk=None,
                                  conductivity=((1.,0.,0.),(0.,1.,0.),(0.,0.,1.)))
        summary = dict(iterations=0, initial_residual=0., residual=0.,
                       nodes=2 * len(axis)**2, tetrahedra=6 * 32**2,
                       generated_W=0., fixed_out_W=0., neumann_out_W=0.,
                       convection_out_W=0., min_K=300., max_K=300.)
        for trip in (0, 20):
            with self.subTest(stop_after=trip):
                stop = Event()
                calls = 0
                original = field.value

                def value(index):
                    nonlocal calls
                    calls += 1
                    if calls == trip:
                        stop.set()
                    return original(index)

                if trip == 0:
                    stop.set()
                # Substitute an already-parsed field: cancellation starts after
                # the I/O phase, either before or during boundary quadrature.
                with patch.object(field, "value", value), patch.object(NodalField, "read", return_value=field):
                    with self.assertRaisesRegex(InterruptedError, "cancelled"):
                        _validate_box_field(pending, summary, stop)
                if trip == 0:
                    self.assertEqual(calls, 0)
                else:
                    self.assertLessEqual(calls, trip + 256 * 4)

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
        # Registered first so dialog and preference cleanups run before the
        # window and all its children are destroyed (unittest uses LIFO).
        self.addCleanup(self._dispose_test_fixture)
        self.win.show()
        self.app.processEvents()

    def _close_test_window(self):
        self.win.dirty = False
        self.assertTrue(self.win.close(), "Test window still owned a running job after close")
        # QWidget.close() hides a top-level widget but does not destroy it.
        # Drain this widget's deletion on the owner thread before the next
        # fixture enters a nested event loop for a solver or file dialog.
        self.win.deleteLater()
        QCoreApplication.sendPostedEvents(self.win, QEvent.Type.DeferredDelete)

    def _dispose_test_fixture(self):
        try:
            self._close_test_window()
        finally:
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

    def test_oversized_process_outputs_fail_closed_and_preserve_previous_field(self):
        import time
        from toxal_desktop.process_capture import SOLVE_STDOUT_LIMIT, DIAGNOSTIC_LIMIT

        # Use the actual installed native solver first, then deliberately
        # noisy Python children through the same real QProcess event loop.
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        prior = self.win.vtk
        field = self.win.view.canvas.field
        native_runner = self.win.runner
        try:
            self.win.runner = sys.executable
            for fd, stream, limit in ((1, "stdout", SOLVE_STDOUT_LIMIT),
                                      (2, "stderr", DIAGNOSTIC_LIMIT)):
                with self.subTest(stream=stream):
                    script = ("import os,time; "
                              f"os.write({fd},b'x'*{limit}); os.write({fd},b'y'); "
                              "time.sleep(30)")
                    started = time.monotonic()
                    self.assertFalse(self.wait_for_study(
                        lambda: self.win._start_job(["-c", script], "Test process")))
                    self.assertLess(time.monotonic() - started, 10)
                    self.assertIn(f"Solver {stream} exceeded the {limit}-byte output limit.",
                                  self.win.console.toPlainText())
                    self.assertIsNone(self.win.job)
                    self.assertIsNone(self.win.job_capture)
                    self.assertEqual(self.win.vtk, prior)
                    self.assertIs(self.win.view.canvas.field, field)
                    self.assertTrue(prior.is_file())
                    self.assertTrue(self.win.run_action.isEnabled())
            # A later valid study must be independent of the failed capture.
        finally:
            self.win.runner = native_runner
        self.assertTrue(self.wait_for_study(self.win.start_solve))

    def test_oversized_mesh_output_rejected_without_accepting_prefix(self):
        import time
        import toxal_desktop.process_capture as capture

        self.win.runner = sys.executable
        self.win.mesh_path = self.directory / "synthetic.msh"
        # Exercise a small limit using the exact same real streaming path;
        # full production mesh boundary is independently tested without Qt.
        with patch.object(capture, "MESH_STDOUT_LIMIT", 128):
            started = time.monotonic()
            self.assertFalse(self.wait_for_study(
                lambda: self.win._start_job(
                    ["-c", "import os,time; os.write(1,b'TOXAL_MESH 1\\n'+b'x'*250);time.sleep(30)"],
                    "Test inspection"), inspection=True))
            self.assertLess(time.monotonic() - started, 10)
        self.assertIn("Solver stdout exceeded the 128-byte output limit.",
                      self.win.console.toPlainText())
        self.assertIsNone(self.win.job)
        self.assertIsNone(self.win.mesh_path)
        self.assertFalse(self.win.mesh_details.isVisible())

    def test_field_validation_keeps_qt_loop_live(self):
        """A main-thread timer must fire even while the validated field is read."""
        from threading import Event, current_thread
        started = Event()
        tick = Event()
        workers = []
        owner = current_thread()
        saved_read = NodalField.read
        timer = QTimer()
        timer.setInterval(10)
        timer.timeout.connect(lambda: tick.set() if started.is_set() else None)
        def held(*args, **kwargs):
            workers.append(current_thread())
            started.set()
            if not tick.wait(0.4):
                raise ValueError("Qt event loop stopped during field validation.")
            return saved_read(*args, **kwargs)
        timer.start()
        try:
            with patch.object(NodalField, "read", side_effect=held):
                self.assertTrue(self.wait_for_study(self.win.start_solve))
        finally:
            timer.stop()
        self.assertTrue(workers)
        self.assertNotEqual(workers[0], owner)
        self.assertIsNotNone(self.win.view.canvas.field)

    def test_cancel_field_validation_preserves_previous_result(self):
        from threading import Event
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        prior = self.win.vtk
        old_field = self.win.view.canvas.field
        going = Event()
        attempted = []
        original = NodalField.read
        def held(*args, **kwargs):
            going.set()
            stop = kwargs.get("stop")
            if stop is not None and stop.wait(0.4):
                raise InterruptedError("Field check cancelled.")
            return original(*args, **kwargs)
        timer = QTimer()
        timer.setInterval(10)
        def cancel_if_ready():
            if going.is_set() and not attempted:
                attempted.append(True)
                self.win.cancel()
        timer.timeout.connect(cancel_if_ready)
        timer.start()
        try:
            with patch.object(NodalField, "read", side_effect=held):
                self.assertFalse(self.wait_for_study(self.win.start_solve))
        finally:
            timer.stop()
        self.assertEqual(attempted, [True])
        self.assertEqual(self.win.vtk, prior)
        self.assertIs(self.win.view.canvas.field, old_field)
        self.assertTrue(prior.is_file())
        self.assertTrue(self.win.result_notice.isVisible())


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

        self._close_test_window()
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

    def populate_mesh_inspection(self):
        data = Path(__file__).resolve().parents[2] / "tests" / "data" / "unit_tetrahedron41.msh"
        self.assertTrue(self.wait_for_study(lambda: self.win.inspect_mesh(data), inspection=True))
        self.assertTrue(self.win.mesh_details.isVisible())
        return self.win.mesh_details.toPlainText()

    def test_new_project_clears_previous_mesh_inspection(self):
        self.populate_mesh_inspection()
        self.win.new_project()
        self.assertFalse(self.win.mesh_details.isVisible())
        self.assertEqual(self.win.mesh_details.toPlainText(), "")

    def _wheel_over_combo(self, combo, steps):
        center = combo.rect().center()
        event = QWheelEvent(QPointF(center), QPointF(combo.mapToGlobal(center)),
                            QPoint(), QPoint(0, steps), Qt.MouseButton.NoButton,
                            Qt.KeyboardModifier.NoModifier, Qt.ScrollPhase.NoScrollPhase, False)
        self.app.sendEvent(combo, event)
        return event.isAccepted()

    def test_unfocused_model_combos_ignore_wheel_and_keep_the_accepted_study(self):
        w = self.win
        e = w.editor
        path = self.directory / "wheel-protection.toxal"
        self.assertTrue(w.save_to(path))
        baseline_bytes = path.read_bytes()
        for page, combo, elsewhere, step in (
            (3, e.material_mode, e.fields["material"], -120),
            (4, e.sides["xmax"][0], e.sides["xmax"][1], 120),
            (5, e.preconditioner, e.fields["study"], -120),
        ):
            with self.subTest(page=page):
                self.assertTrue(w.open_path(path))
                self.assertTrue(self.wait_for_study(w.start_solve), w.console.toPlainText())
                field = w.view.canvas.field
                model = e.text()
                selection = combo.currentData(), combo.currentText()
                e.tree.setCurrentItem(e.tree.topLevelItem(page))
                elsewhere.setFocus()
                self.assertTrue(combo.isVisible())
                self.assertTrue(elsewhere.hasFocus())
                handled = self._wheel_over_combo(combo, step)
                self.assertEqual((combo.currentData(), combo.currentText()), selection)
                self.assertFalse(handled)
                self.assertEqual(e.text(), model)
                self.assertFalse(w.dirty)
                self.assertIs(w.view.canvas.field, field)
                self.assertTrue(w.export_action.isEnabled())
                self.assertEqual(path.read_bytes(), baseline_bytes)

    def test_focused_model_combos_preserve_keyboard_and_wheel_selection(self):
        e = self.win.editor
        for page, combo in ((3, e.material_mode), (4, e.sides["xmax"][0]),
                            (5, e.preconditioner)):
            with self.subTest(page=page):
                e.tree.setCurrentItem(e.tree.topLevelItem(page))
                combo.setFocus(Qt.FocusReason.TabFocusReason)
                self.assertTrue(combo.hasFocus())
                start = combo.currentIndex()
                shift = 1 if start < combo.count()-1 else -1
                QTest.keyClick(combo, Qt.Key.Key_Down if shift > 0 else Qt.Key.Key_Up)
                self.assertEqual(combo.currentIndex(), start+shift)
                self.assertTrue(self._wheel_over_combo(combo, 120*shift))
                self.assertEqual(combo.currentIndex(), start)

    def test_switch_boundary_units_does_not_solve_with_the_previous_value(self):
        w = self.win
        kind, value, ambient = w.editor.sides["xmax"]
        self.assertEqual((kind.currentData(), value.text(), ambient.text()), ("convection", "12", "300"))
        self.assertTrue(self.wait_for_study(w.start_solve))
        self.assertIn("Convective power 75 W", w.summary.text())
        target = self.directory / "boundary-units.toxal"
        self.assertTrue(w.save_to(target))
        saved = target.read_bytes()

        kind.setCurrentIndex(kind.findData("outward_flux"))
        # The old h=12 W/(m² K) is not an outward flux of 12 W/m².
        self.assertEqual((value.text(), ambient.text()), ("", ""))
        with patch.object(w, "_start_job", wraps=w._start_job) as launch:
            w.start_solve()
            launch.assert_not_called()
        self.assertIn("xmax boundary value", w.console.toPlainText())
        self.assertFalse(w.save_to(target))
        self.assertEqual(target.read_bytes(), saved)
        value.setText("24")
        self.assertTrue(self.wait_for_study(w.start_solve))
        field = w.view.canvas.field
        self.assertAlmostEqual(field.value((8, 0, 0)), 394.0, places=8)
        self.assertIn("Prescribed outward flux power 6 W", w.summary.text())

        kind.setCurrentIndex(kind.findData("temperature"))
        self.assertEqual(value.text(), "")
        value.setText("370")
        kind.setCurrentIndex(kind.findData("insulated"))
        self.assertFalse(value.isEnabled())
        self.assertEqual(value.text(), "")
        for mode, expected in (("convection", ("12", "300")),
                               ("outward_flux", ("24", "")),
                               ("temperature", ("370", "")),
                               ("convection", ("12", "300"))):
            kind.setCurrentIndex(kind.findData(mode))
            self.assertEqual((value.text(), ambient.text()), expected)
        self.assertTrue(self.wait_for_study(w.start_solve))
        self.assertIn("Convective power 75 W", w.summary.text())
        other_kind, other_value, other_ambient = w.editor.sides["ymax"]
        other_kind.setCurrentIndex(other_kind.findData("convection"))
        self.assertEqual((other_value.text(), other_ambient.text()), ("", ""))

    def test_boundary_drafts_do_not_leak_across_projects(self):
        w = self.win
        kind, value, ambient = w.editor.sides["xmax"]
        path = self.directory / "film-only.toxal"
        w.editor.set_boundary("xmax", "convection", "17", "310")
        self.assertTrue(w.save_to(path))
        kind.setCurrentIndex(kind.findData("outward_flux"))
        value.setText("-800")
        kind.setCurrentIndex(kind.findData("convection"))
        self.assertTrue(w.open_path(path))
        self.assertEqual((value.text(), ambient.text()), ("17", "310"))
        kind.setCurrentIndex(kind.findData("outward_flux"))
        self.assertEqual((value.text(), ambient.text()), ("", ""))
        value.setText("700")
        with patch.object(QMessageBox, "question", return_value=QMessageBox.StandardButton.Discard):
            w.new_project()
        self.assertEqual((value.text(), ambient.text()), ("12", "300"))
        kind.setCurrentIndex(kind.findData("outward_flux"))
        self.assertEqual((value.text(), ambient.text()), ("", ""))

    def test_reload_saved_project_preserves_result_when_unchanged_and_updates_from_disk(self):
        w = self.win
        self.assertFalse(w.reload_action.isEnabled())
        path = self.directory / "reload.toxal"
        self.assertTrue(w.save_to(path))

        def start():
            w.start_solve()
            self.assertFalse(w.reload_action.isEnabled())

        self.assertTrue(self.wait_for_study(start))
        accepted = w.view.canvas.field
        self.assertTrue(w.reload_action.isEnabled())
        with patch.object(QMessageBox, "question") as ask:
            w.reload_action.trigger()
            ask.assert_not_called()
        self.assertIs(w.view.canvas.field, accepted)

        replacement = path.read_bytes().replace(b" isotropic 2", b" isotropic 7", 1)
        self.assertIn(b"isotropic 7", replacement)
        path.write_bytes(replacement)
        w.reload_action.trigger()
        self.assertEqual(float(w.editor.fields["k"].text()), 7)
        self.assertIsNone(w.view.canvas.field)
        self.assertFalse(w.dirty)
        self.assertEqual(path.read_bytes(), replacement)

    def test_reload_saved_project_only_discards_edits_after_confirmation_and_a_valid_load(self):
        w = self.win
        path = self.directory / "unsaved.toxal"
        self.assertTrue(w.save_to(path))
        original = path.read_bytes()
        w.editor.fields["k"].setText("9")
        btn = QMessageBox.StandardButton
        with patch.object(QMessageBox, "question", return_value=btn.Cancel) as ask:
            w.reload_action.trigger()
            self.assertEqual(ask.call_args.args[-1], btn.Cancel)
        self.assertEqual(w.editor.fields["k"].text(), "9")
        self.assertTrue(w.dirty)

        for contents in (None, b"invalid project"):
            with self.subTest(contents=contents):
                if contents is None:
                    path.unlink()
                else:
                    path.write_bytes(contents)
                with patch.object(QMessageBox, "question", return_value=btn.Discard):
                    w.reload_action.trigger()
                self.assertEqual(w.editor.fields["k"].text(), "9")
                self.assertTrue(w.dirty)
        path.write_bytes(original)
        with patch.object(QMessageBox, "question", return_value=btn.Discard):
            w.reload_action.trigger()
        self.assertEqual(float(w.editor.fields["k"].text()), 2)
        self.assertFalse(w.dirty)
        self.assertEqual(path.read_bytes(), original)

    def test_open_project_only_clears_inspection_on_success(self):
        path = self.directory / "saved.toxal"
        self.assertTrue(self.win.save_to(path))
        prior = self.populate_mesh_inspection()
        bad = self.directory / "bad.toxal"
        bad.write_text("not a project", encoding="ascii")
        self.assertFalse(self.win.open_path(bad))
        self.assertTrue(self.win.mesh_details.isVisible())
        self.assertEqual(self.win.mesh_details.toPlainText(), prior)
        self.assertTrue(self.win.open_path(path))
        self.assertFalse(self.win.mesh_details.isVisible())
        self.assertEqual(self.win.mesh_details.toPlainText(), "")

    def test_cancel_new_project_keeps_previous_mesh_inspection(self):
        prior = self.populate_mesh_inspection()
        self.win.editor.fields["lx"].setText("0.3")
        with patch.object(QMessageBox, "question", return_value=QMessageBox.StandardButton.Cancel):
            self.win.new_project()
        self.assertTrue(self.win.dirty)
        self.assertTrue(self.win.mesh_details.isVisible())
        self.assertEqual(self.win.mesh_details.toPlainText(), prior)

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

    def test_temperature_slice_png_exports_true_scale_and_native_values(self):
        self.assertFalse(self.win.slice_image_action.isEnabled())
        self.win.editor.fields["ly"].setText("0.25")
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        self.assertTrue(self.win.slice_image_action.isEnabled())
        view = self.win.view
        self.assertEqual(view.canvas.normal, 2)
        image_path = self.directory / "wall"
        with patch.object(QFileDialog, "getSaveFileName", return_value=(str(image_path), "")) as picker:
            self.win.slice_image_action.trigger()
        self.assertIn("slice-z001.png", picker.call_args.args[2])
        image = QImage(str(image_path.with_suffix(".png")))
        self.assertFalse(image.isNull())
        self.assertEqual((image.width(), image.height()), (1200, 800))
        self.assertEqual(image.text("Slice"), "XY at Z=0.25 m")
        self.assertEqual(len(image.text("Limits (K)").split(",")), 2)
        low, high = map(float, image.text("Limits (K)").split(","))
        self.assertAlmostEqual(low, 325.)
        self.assertAlmostEqual(high, 400.)
        self.assertEqual(image.text("Geometry"), "Physical aspect ratio")
        left, top, width, height = map(float, image.text("Plot rectangle").split(","))
        self.assertAlmostEqual(width / height, 2.0)
        y = round(top + height / 2)
        for fraction, expected_kelvin in ((.25,381.25),(.75,343.75)):
            expected_index = round(255 * (expected_kelvin - 325) / 75)
            self.assertEqual(image.pixelColor(round(left + width * fraction), y),
                             view.canvas.palette_colors[expected_index])
        stretched = self.directory / "stretched.png"
        view.fill_plot.setChecked(True)
        self.assertTrue(self.win.export_slice_image_to(stretched))
        image = QImage(str(stretched))
        self.assertEqual(image.text("Geometry"), "Not to scale")
        self.assertEqual(tuple(map(float, image.text("Limits (K)").split(","))), (low, high))

    def test_locked_temperature_scale_keeps_colors_comparable_across_solves(self):
        w, view = self.win, self.win.view
        self.assertFalse(view.lock_scale.isEnabled())
        self.assertTrue(self.wait_for_study(w.start_solve))
        reference = (view.canvas.low, view.canvas.high)
        self.assertAlmostEqual(reference[0], 325.)
        self.assertAlmostEqual(reference[1], 400.)
        view.canvas.probe_node(0, 0)
        selected = view.canvas.selected
        view.lock_scale.setChecked(True)
        self.assertEqual(view.canvas.selected, selected)
        w.editor.set_boundary("xmin", "temperature", "440")
        self.assertIsNone(view.canvas.field)
        self.assertTrue(view.lock_scale.isChecked())
        self.assertTrue(self.wait_for_study(w.start_solve), w.console.toPlainText())
        self.assertEqual((view.canvas.low, view.canvas.high), reference)
        self.assertGreater(view.canvas.clipped_high, 0)
        self.assertIn("above", view.scale_note.text())
        w.find_hottest_action.trigger()
        self.assertTrue(view.canvas.copy_selected_node())
        self.assertEqual(float(self.app.clipboard().text().split(",")[-1]), 440.)
        path = self.directory / "locked.png"
        self.assertTrue(w.export_slice_image_to(path))
        image = QImage(str(path))
        self.assertEqual(image.text("Scale mode"), "Locked to reference")
        self.assertEqual(image.text("Clipped nodes"), f"0 below, {view.canvas.clipped_high} above")
        self.assertEqual(tuple(map(float, image.text("Limits (K)").split(","))), reference)

        w.editor.set_boundary("xmin", "convection", "12", "375")
        w.editor.set_boundary("xmax", "convection", "12", "375")
        self.assertTrue(self.wait_for_study(w.start_solve), w.console.toPlainText())
        index = round(255 * (375. - reference[0]) / (reference[1] - reference[0]))
        self.assertEqual(view.canvas.image.pixelColor(0, 0), view.canvas.palette_colors[index])
        w.editor.set_boundary("xmin", "convection", "12", "300")
        w.editor.set_boundary("xmax", "convection", "12", "300")
        self.assertTrue(self.wait_for_study(w.start_solve), w.console.toPlainText())
        self.assertEqual(view.canvas.clipped_low, view.canvas.w * view.canvas.h)
        self.assertEqual(view.canvas.clipped_high, 0)
        self.assertEqual(view.canvas.image.pixelColor(0, 0), view.canvas.palette_colors[0])
        view.lock_scale.setChecked(False)
        self.assertFalse(view.lock_scale.isEnabled())
        self.assertEqual(view.canvas.image.pixelColor(0, 0), view.canvas.palette_colors[128])

    def test_box_comparison_restores_same_physical_slice_and_refreshes_tracked_probe(self):
        w, view = self.win, self.win.view
        self.assertTrue(self.wait_for_study(w.start_solve))
        view.plane.setCurrentIndex(2)
        view.slider.setValue(view.slider.maximum())
        desired = (view.canvas.normal, view.canvas.level)
        self.assertGreater(desired[1], 0)
        view.track_probe.setChecked(True)
        view.canvas.probe_node(0, 0)
        self.assertTrue(view.canvas.copy_selected_node())
        old = tuple(map(float, self.app.clipboard().text().split(",")))
        self.assertEqual(old[-1], 400.)
        first = self.directory / "before.csv"
        self.assertTrue(w.export_slice_to(first))

        for new in ("420", "440"):
            w.editor.set_boundary("xmin", "temperature", new)
            self.assertIsNone(view.canvas.field)
            self.assertEqual(view.probe.text(), "")
            self.assertFalse(w.slice_export_action.isEnabled())
            self.assertFalse(w.probe_export_action.isEnabled())
            self.assertFalse(view.canvas.copy_selected_node())
        self.assertTrue(self.wait_for_study(w.start_solve), w.console.toPlainText())
        self.assertEqual((view.canvas.normal, view.canvas.level), desired)
        self.assertEqual(view.canvas.selected, (0, 0))
        self.assertTrue(w.probe_export_action.isEnabled())
        self.assertTrue(view.canvas.copy_selected_node())
        self.assertEqual(tuple(map(float, self.app.clipboard().text().split(","))), (*old[:-1], 440.))
        second = self.directory / "after.csv"
        self.assertTrue(w.export_slice_to(second))
        rows = [list(csv.reader(path.read_text().splitlines()))[1:] for path in (first, second)]
        self.assertEqual([row[:3] for row in rows[0]], [row[:3] for row in rows[1]])
        self.assertNotEqual(rows[0], rows[1])

    def test_box_comparison_drops_bookmark_for_a_different_grid_or_opened_project(self):
        w, view = self.win, self.win.view
        path = self.directory / "original.toxal"
        self.assertTrue(w.save_to(path))
        self.assertTrue(self.wait_for_study(w.start_solve))
        view.track_probe.setChecked(True)
        view.slider.setValue(view.slider.maximum())
        view.canvas.probe_node(0, 0)
        w.editor.fields["lz"].setText("0.55")
        self.assertTrue(self.wait_for_study(w.start_solve))
        self.assertEqual(view.canvas.level, view.slider.maximum() // 2)
        self.assertIsNone(view.canvas.selected)
        self.assertFalse(w.probe_export_action.isEnabled())

        self.assertTrue(w.open_path(path))
        self.assertTrue(self.wait_for_study(w.start_solve))
        view.slider.setValue(view.slider.maximum())
        view.canvas.probe_node(0, 0)
        w.editor.set_boundary("xmin", "temperature", "440")
        self.assertTrue(w.open_path(path))
        self.assertTrue(self.wait_for_study(w.start_solve))
        self.assertEqual(view.canvas.level, view.slider.maximum() // 2)
        self.assertIsNone(view.canvas.selected)
        self.assertFalse(w.probe_export_action.isEnabled())

    def test_box_comparison_preserves_slice_without_reviving_untracked_probe(self):
        w, view = self.win, self.win.view
        self.assertTrue(self.wait_for_study(w.start_solve))
        view.slider.setValue(view.slider.maximum())
        view.canvas.probe_node(0, 0)
        self.assertFalse(view.track_probe.isChecked())
        w.editor.set_boundary("xmin", "temperature", "440")
        self.assertTrue(self.wait_for_study(w.start_solve))
        self.assertEqual(view.canvas.level, view.slider.maximum())
        self.assertIsNone(view.canvas.selected)
        self.assertFalse(w.probe_export_action.isEnabled())

    def test_locked_temperature_scale_resets_on_new_project_and_png_picker_rejects_change(self):
        w, view = self.win, self.win.view
        self.assertTrue(self.wait_for_study(w.start_solve))
        target = self.directory / "existing-scale.png"
        target.write_bytes(b"previous")
        def picker(*_):
            view.lock_scale.setChecked(True)
            return str(target), ""
        with patch.object(QFileDialog, "getSaveFileName", side_effect=picker):
            w.slice_image_action.trigger()
        self.assertEqual(target.read_bytes(), b"previous")
        self.assertIn("Plot scale changed", w.console.toPlainText())
        self.assertTrue(view.lock_scale.isChecked())
        w.new_project()
        self.assertFalse(view.lock_scale.isChecked())

    def test_temperature_slice_png_preserves_destination_if_selection_changes(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        target = self.directory / "existing.png"
        previous = b"existing destination"
        target.write_bytes(previous)

        def picker(*_):
            self.win.view.plane.setCurrentIndex(0)
            return str(target), ""

        with patch.object(QFileDialog, "getSaveFileName", side_effect=picker):
            self.win.slice_image_action.trigger()
        self.assertEqual(target.read_bytes(), previous)
        self.assertIn("Selected slice changed", self.win.console.toPlainText())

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

    def test_result_identity_tracks_native_solve_reports_and_model_edits(self):
        w = self.win
        self.assertIn("No accepted thermal result", w.result_state.text())
        self.assertTrue(w.result_identity.isHidden())
        self.assertFalse(w.copy_summary_action.isEnabled())
        self.assertEqual(w.result_state.accessibleName(), "Thermal result status")
        w.editor.fields["project"].setText("provenance-wall")
        self.assertTrue(self.wait_for_study(w.start_solve), w.console.toPlainText())

        def expected():
            return {
                "Project": w.editor.fields["project"].text(),
                "Study": w.editor.fields["study"].text(),
                "Accepted input SHA-256": hashlib.sha256(w.study_project.read_bytes()).hexdigest(),
                "Accepted VTK SHA-256": hashlib.sha256(w.vtk.read_bytes()).hexdigest(),
                "Accepted runner SHA-256": hashlib.sha256(Path(RUNNER).read_bytes()).hexdigest(),
            }

        def check_artifacts(fields, state, name):
            self.assertEqual(w.result_state.text(), state)
            self.assertFalse(w.result_identity.isHidden())
            for key, value in fields.items():
                if key.endswith("SHA-256"):
                    self.assertIn(value[:12], w.result_identity.text())
                self.assertIn(f"{key}: {value}", w.result_identity.accessibleDescription())
            self.assertTrue(w.result_identity.textInteractionFlags() &
                            Qt.TextInteractionFlag.TextSelectableByKeyboard)
            w.copy_summary_action.trigger()
            text = self.app.clipboard().text()
            for key, value in {**fields, "Result status": state}.items():
                self.assertIn(f"{key}: {value}", text)
            path = self.directory / name
            self.assertTrue(w.export_slice_image_to(path), w.console.toPlainText())
            image = QImage(str(path))
            self.assertFalse(image.isNull())
            for key, value in {**fields, "Result status": state}.items():
                self.assertEqual(image.text(key), value)
            # The provenance caption is actually rendered in the designated
            # band; metadata alone would not survive a flattened screenshot.
            ink = sum(image.pixelColor(x, y) != QColor("white")
                      for y in range(112, 128) for x in range(40, 1160))
            self.assertGreater(ink, 80, "Missing visible provenance caption")

        first = expected()
        check_artifacts(first, "Accepted result", "current.png")
        # A new solver choice does not change the identity of an accepted result.
        w.runner = str(self.directory / "not-the-accepted-runner")
        self.assertTrue(w.copy_summary_action.isEnabled())
        check_artifacts(first, "Accepted result", "runner-changed.png")
        w.runner = RUNNER
        w.editor.fields["project"].setText("replacement-wall")
        w.editor.fields["source"].setText("40")
        self.assertIn("No accepted thermal result", w.result_state.text())
        self.assertTrue(w.result_identity.isHidden())
        self.assertFalse(w.result_identity.text())
        self.assertFalse(w.result_identity.toolTip())
        self.assertFalse(w.copy_summary_action.isEnabled())
        self.assertFalse(w.export_slice_image_to(self.directory / "invalidated.png"))
        self.assertTrue(self.wait_for_study(w.start_solve), w.console.toPlainText())
        second = expected()
        self.assertNotEqual(first["Accepted input SHA-256"], second["Accepted input SHA-256"])
        self.assertNotEqual(first["Accepted VTK SHA-256"], second["Accepted VTK SHA-256"])
        check_artifacts(second, "Accepted result", "replacement.png")

    def test_result_identity_distinguishes_previous_during_rerun_and_failure(self):
        w = self.win
        self.assertTrue(self.wait_for_study(w.start_solve))
        old = w.study_provenance
        old_field = w.view.canvas.field
        old_hashes = old.report_fields("Accepted result")
        self.assertEqual(w.result_state.text(), "Accepted result")

        class DelayedProcess(QProcess):
            def setProgram(self, _program):
                super().setProgram(sys.executable)

            def setArguments(self, _arguments):
                super().setArguments(["-c", "import time; time.sleep(30)"])

        def start_cancel():
            w.start_solve()
            self.assertEqual(w.result_state.text(),
                             "Previous accepted result — new solve in progress")
            self.assertIs(w.view.canvas.field, old_field)
            self.assertEqual(w.study_provenance, old)
            self.assertIn(old.input_sha256[:12], w.result_identity.text())
            self.assertFalse(w.export_action.isEnabled())
            self.assertFalse(w.copy_summary_action.isEnabled())
            w.cancel()

        # The picker runs a nested UI event loop. A failure during it changes
        # the report status even when the previously accepted field is unchanged.
        destination = self.directory / "state-race.png"
        def pick_then_cancel(*_args, **_kwargs):
            with patch("toxal_desktop.app.QProcess", DelayedProcess):
                self.assertFalse(self.wait_for_study(start_cancel))
            return str(destination), "PNG image (*.png)"
        with patch.object(QFileDialog, "getSaveFileName", side_effect=pick_then_cancel):
            w.slice_image_action.trigger()
        self.assertFalse(destination.exists())
        self.assertIn("Result status changed", w.statusBar().currentMessage())
        state = "Previous accepted result — latest solve did not complete"
        self.assertEqual(w.result_state.text(), state)
        self.assertEqual(w.study_provenance, old)
        self.assertTrue(w.export_slice_image_to(self.directory / "previous.png"))
        png = QImage(str(self.directory / "previous.png"))
        self.assertEqual(png.text("Result status"), state)
        for key, value in old_hashes.items():
            if key != "Result status":
                self.assertEqual(png.text(key), value)
        w.copy_summary_action.trigger()
        self.assertIn(f"Result status: {state}", self.app.clipboard().text())
        self.assertIn(old.runner_sha256, self.app.clipboard().text())
        self.assertTrue(self.wait_for_study(w.start_solve), w.console.toPlainText())
        self.assertIsNot(w.view.canvas.field, old_field)
        self.assertEqual(w.study_provenance, old)
        self.assertEqual(w.result_state.text(), "Accepted result")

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

    def test_box_volume_average_uses_tetrahedra_and_copies_the_result(self):
        fields = self.win.editor.fields
        for key, value in (("lx", "0.5"), ("ly", "0.25"), ("lz", "0.375"),
                           ("nx", "4"), ("ny", "2"), ("nz", "3"),
                           ("k", "2"), ("source", "1200")):
            fields[key].setText(value)
        for kind, source, hot, cold in (("heated", "1200", "310", "310"),
                                        ("linear", "0", "400", "300"),
                                        ("uniform", "0", "300", "300")):
            with self.subTest(kind=kind):
                fields["source"].setText(source)
                self.win.editor.set_boundary("xmin", "temperature", hot)
                self.win.editor.set_boundary("xmax", "temperature", cold)
                self.assertTrue(self.wait_for_study(self.win.start_solve),
                                self.win.console.toPlainText())
                lines = self.win.vtk.read_text(encoding="ascii").splitlines()
                pi = next(i for i, line in enumerate(lines) if line.startswith("POINTS "))
                ci = next(i for i, line in enumerate(lines) if line.startswith("CELLS "))
                ti = lines.index("SCALARS temperature double 1") + 2
                nodes = int(lines[pi].split()[1])
                cells = int(lines[ci].split()[1])
                xyz = [tuple(map(float, row.split())) for row in lines[pi+1:pi+1+nodes]]
                values = list(map(float, lines[ti:ti+nodes]))

                def volume_and_integral(row):
                    indices = tuple(map(int, row.split()[1:]))
                    a, b, c, d = (xyz[i] for i in indices)
                    x, y, z = ([u - v for u, v in zip(q, a, strict=True)] for q in (b, c, d))
                    volume = abs(
                        x[0] * (y[1] * z[2] - y[2] * z[1])
                        - x[1] * (y[0] * z[2] - y[2] * z[0])
                        + x[2] * (y[0] * z[1] - y[1] * z[0])) / 6
                    return volume, volume * math.fsum(values[i] / 4 for i in indices)

                volumes, integrals = zip(*(volume_and_integral(row)
                                           for row in lines[ci+1:ci+1+cells]), strict=True)
                self.assertAlmostEqual(math.fsum(volumes), 0.5 * 0.25 * 0.375, places=14)
                oracle = math.fsum(integrals) / math.fsum(volumes)
                if kind == "heated":
                    self.assertGreater(abs(oracle - math.fsum(values) / nodes), 0.1)
                else:
                    self.assertAlmostEqual(oracle, (float(hot) + float(cold)) / 2, places=6)
                display = re.search(r"^Volume-average temperature ([0-9.eE+-]+) K$",
                                    self.win.summary.text(), re.MULTILINE)
                self.assertIsNotNone(display)
                self.assertAlmostEqual(float(display[1]), oracle, places=8)
                self.win.copy_summary_action.trigger()
                self.assertIn(display[0], QApplication.clipboard().text())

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

    def test_signed_face_power_breakdown_shows_cancellation_and_reversal(self):
        editor = self.win.editor
        editor.fields["source"].setText("0")
        for hot, cold, sign in (("400", "300", 1), ("300", "400", -1)):
            with self.subTest(hot=hot):
                editor.set_boundary("xmin", "convection", "8", hot)
                editor.set_boundary("xmax", "convection", "8", cold)
                editor.set_boundary("ymin", "outward_flux", "-16")
                editor.set_boundary("ymax", "outward_flux", "16")
                editor.set_boundary("zmax", "outward_flux", "0")
                self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
                summary = self.win.summary.text()
                # Opposed Y fluxes are antisymmetric and contribute zero to the
                # average of either X face. Along X, R''=1/8+0.5/2+1/8.
                self.assertIn(f"X min: {-50 * sign:+d} W", summary)
                self.assertIn(f"X max: {50 * sign:+d} W", summary)
                self.assertIn("Y min: -4 W", summary)
                self.assertIn("Y max: +4 W", summary)
                self.assertIn("Z max: 0 W", summary)
                self.assertNotIn("Z min:", summary)
                self.win.copy_summary_action.trigger()
                self.assertIn(f"X max: {50 * sign:+d} W", QApplication.clipboard().text())

    def test_vtk_and_bundle_export_suggest_distinct_study_names(self):
        self.win.editor.fields["project"].setText("thermal-wall")
        for study in ("baseline", "insulated"):
            self.win.editor.fields["study"].setText(study)
            self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
            for export, name in ((self.win.export_dialog, f"thermal-wall-{study}-temperature.vtk"),
                                 (self.win.export_bundle_dialog, f"thermal-wall-{study}-study.zip")):
                with self.subTest(study=study, name=name):
                    with patch("toxal_desktop.app.QFileDialog.getSaveFileName",
                               return_value=("", "")) as choose:
                        export()
                    self.assertEqual(choose.call_args.args[2], name)
        self.assertTrue(self.win.export_action.isEnabled())
        self.assertTrue(self.win.bundle_action.isEnabled())

    def test_long_study_names_keep_distinct_export_suggestions(self):
        self.win.editor.fields["project"].setText("box_project")
        prefix = "comparison-" + "wall-" * 7
        def proposed_bundle_name():
            with patch("toxal_desktop.app.QFileDialog.getSaveFileName",
                       return_value=("", "")) as choose:
                self.win.export_bundle_dialog()
            return choose.call_args.args[2]

        names = []
        for suffix in ("north", "south"):
            self.win.editor.fields["study"].setText(prefix + suffix)
            self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
            names.append(proposed_bundle_name())
        self.assertNotEqual(*names)
        self.assertTrue(names[1].endswith("-study.zip"))
        self.assertRegex(names[1], r"^box_project-[A-Za-z0-9_-]{40}~[a-f0-9]{16}-study\.zip$")
        self.assertEqual(proposed_bundle_name(), names[1])

    def test_export_suggestions_distinguish_ambiguous_ids_and_case(self):
        names = []
        for project, study in (("thermal-wall", "burst"), ("thermal", "wall-burst"),
                               ("THERMAL", "wall-burst"), ("THERMAL-WALL", "burst")):
            self.win.editor.fields["project"].setText(project)
            self.win.editor.fields["study"].setText(study)
            self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
            row = []
            for export in (self.win.export_dialog, self.win.export_bundle_dialog,
                           self.win.export_slice_dialog):
                with patch("toxal_desktop.app.QFileDialog.getSaveFileName",
                           return_value=("", "")) as choose:
                    export()
                row.append(choose.call_args.args[2])
            names.append(row)
        for extension, suggestions in zip(("VTK", "ZIP", "CSV"), zip(*names)):
            with self.subTest(extension=extension):
                self.assertEqual(len({name.casefold() for name in suggestions}), len(names))
        self.assertEqual(names[0][:2], [
            "thermal-wall-burst-temperature.vtk", "thermal-wall-burst-study.zip"
        ])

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

    def wait_for_flux(self, start):
        signal = self.win.flux_export_finished
        loop = QEventLoop()
        outcome = []
        def finish(ok):
            outcome.append(ok)
            loop.quit()
        signal.connect(finish)
        timer = QTimer()
        timer.setSingleShot(True)
        timer.timeout.connect(loop.quit)
        try:
            timer.start(5000)
            start()
            if not outcome:
                loop.exec()
        finally:
            timer.stop()
            signal.disconnect(finish)
        self.assertEqual(len(outcome), 1)
        return outcome[0]

    def test_sync_exports_keep_a_destination_changed_during_save(self):
        from toxal_desktop import app as desktop
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        saved = desktop.QSaveFile
        for ext, export in (("vtk", self.win.export_to), ("csv", self.win.export_slice_to),
                            ("zip", self.win.export_bundle_to), ("flux.csv", self.win.export_flux_to)):
            for existed in (False, True):
                path = self.directory / f"other-{existed}.{ext}"
                latest = b"New version from the other program"
                if existed:
                    path.write_bytes(b"Previous version")
                writes = []
                class ConcurrentEditSaveFile(saved):
                    def write(self, chunk):
                        result = super().write(chunk)
                        if not writes:
                            path.write_bytes(latest)
                            writes.append(True)
                        return result
                with self.subTest(ext=ext, existed=existed), \
                        patch.object(desktop, "QSaveFile", ConcurrentEditSaveFile), \
                        patch.object(self.win, "_export_error") as failed:
                    self.assertFalse(export(path))
                    self.assertEqual(path.read_bytes(), latest)
                    self.assertIn("Destination changed", str(failed.call_args.args[1]))
                    self.assertTrue(self.win.export_action.isEnabled())

    def test_box_flux_gui_keeps_processing_events_and_refuses_a_changed_destination(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        destination = self.directory / "changed.csv"
        destination.write_text("initial", encoding="ascii")
        heartbeat = []
        def start():
            with patch.object(QFileDialog, "getSaveFileName", return_value=(str(destination), "")):
                self.win.flux_export_action.trigger()
            self.assertFalse(self.win.flux_export_action.isEnabled())
            self.assertTrue(self.win.editor.isEnabled())
            # Main-thread action after export dispatch but before its publication.
            def modify():
                heartbeat.append(True)
                destination.write_text("external edit with different length", encoding="ascii")
            QTimer.singleShot(0, modify)
        with patch.object(self.win, "_export_error") as error:
            self.assertFalse(self.wait_for_flux(start))
        self.assertEqual(heartbeat, [True])
        self.assertEqual(destination.read_text(), "external edit with different length")
        self.assertIn("changed", str(error.call_args.args[1]))
        self.assertTrue(self.win.flux_export_action.isEnabled())

    def test_box_flux_gui_edit_cancels_only_pending_export(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        destination = self.directory / "keep.csv"
        destination.write_bytes(b"existing")
        def start():
            with patch.object(QFileDialog, "getSaveFileName", return_value=(str(destination), "")):
                self.win.flux_export_action.trigger()
            self.win.editor.fields["k"].setText("3")
        self.assertFalse(self.wait_for_flux(start))
        self.assertEqual(destination.read_bytes(), b"existing")
        self.assertFalse(self.win.flux_export_action.isEnabled())

    def test_box_flux_csv_uses_native_cell_order_and_units(self):
        self.assertFalse(self.win.flux_export_action.isEnabled())
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        self.assertTrue(self.win.flux_export_action.isEnabled())
        out = self.directory / "box-flux.csv"
        with patch.object(QFileDialog, "getSaveFileName", return_value=(str(out), "")) as picker:
            self.assertTrue(self.wait_for_flux(self.win.flux_export_action.trigger))
        self.assertTrue(picker.call_args.args[2].endswith("-cell-heat-flux.csv"))
        with out.open(newline="") as stream:
            reader = csv.reader(stream)
            self.assertEqual(next(reader), ["cell_id", "centroid_x_m", "centroid_y_m",
                                           "centroid_z_m", "qx_W_m2", "qy_W_m2", "qz_W_m2"])
            observed = list(reader)
        words = self.win.vtk.read_text(encoding="ascii").split()
        ip = words.index("POINTS")
        nc = int(words[words.index("CELLS") + 1])
        points = [tuple(map(float, words[i:i+3])) for i in
                  range(ip+3, ip+3+3*int(words[ip+1]), 3)]
        ic = words.index("CELLS")+3
        iq = words.index("heat_flux")+2
        self.assertEqual(len(observed), nc)
        self.assertTrue(any(float(row[4]) != 0 for row in observed))
        for j,row in enumerate(observed):
            nodes = list(map(int, words[ic+5*j+1:ic+5*j+5]))
            xyz = [sum(points[n][k] for n in nodes)/4 for k in range(3)]
            flux = list(map(float, words[iq+3*j:iq+3*j+3]))
            self.assertEqual(int(row[0]), j)
            for got, want in zip(map(float,row[1:]), xyz + flux):
                self.assertAlmostEqual(got, want, places=13)
        self.win.editor.fields["k"].setText("3")
        self.assertFalse(self.win.flux_export_action.isEnabled())
        self.assertFalse(self.win.export_flux_to(self.directory / "stale.csv"))

    def test_box_flux_export_does_not_replace_file_on_vtk_mismatch(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        out = self.directory / "keep.csv"
        out.write_bytes(b"existing results")
        accepted = self.win.view.canvas.field
        path = self.win.vtk
        content = path.read_text(encoding="ascii").splitlines(keepends=True)
        first = content.index("VECTORS heat_flux double\n") + 1
        content[first] = "0 0 0\n" if content[first].strip() != "0 0 0" else "1 0 0\n"
        path.write_text("".join(content), encoding="ascii")
        with patch.object(QMessageBox, "warning"), patch.object(self.win, "_export_error") as error:
            self.assertFalse(self.win.export_flux_to(out))
        self.assertIn("accepted", str(error.call_args.args[1]))
        self.assertEqual(out.read_bytes(), b"existing results")
        self.assertIs(self.win.view.canvas.field, accepted)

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

    def test_box_small_temperature_difference_is_visible_and_copyable(self):
        editor = self.win.editor
        editor.set_boundary("xmin", "temperature", "300")
        editor.set_boundary("xmax", "temperature", "300.0000001")
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        canvas = self.win.view.canvas
        low, high = min(canvas.field.values), max(canvas.field.values)
        self.assertGreater(high-low, 0)
        self.assertLess(high-low, 0.000001)
        self.assertNotEqual(canvas.image.pixelColor(0, 0), canvas.image.pixelColor(canvas.w-1, 0))
        summary = next(s for s in self.win.summary.text().splitlines() if s.startswith("Temperature "))
        _, cold, sep, hot, kelvin = summary.split()
        self.assertEqual((sep, kelvin), ("–", "K"))
        self.assertLess(float(cold), float(hot))
        self.win.copy_summary_action.trigger()
        self.assertIn(summary, self.app.clipboard().text())
        self.assertIn(repr(low), canvas.toolTip())
        self.assertIn(repr(high), canvas.toolTip())
        self.assertIn("K", canvas.toolTip())
        editor.fields["k"].setText("3")
        self.assertEqual(canvas.toolTip(), "")

    def test_box_legend_fallback_preserves_positive_span_when_labels_cannot_fit(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        canvas = self.win.view.canvas
        # Adjacent doubles may need 17 significant digits to look different.
        low = 300.0
        high = math.nextafter(low, math.inf)
        canvas.low, canvas.high = low, high
        labels = canvas.legend_labels(1000, len)
        self.assertLess(float(labels[0].removesuffix(" K")), float(labels[1].removesuffix(" K")))
        narrow = canvas.legend_labels(18, len)
        self.assertEqual(len(narrow), 1)
        self.assertTrue(narrow[0].startswith("ΔT "))
        self.assertAlmostEqual(float(narrow[0].split()[1]) / (high-low), 1, delta=0.0005)

    def _near_equilibrium_wall(self, ambient, delta):
        editor = self.win.editor
        editor.set_boundary("xmin", "temperature", repr(ambient + delta))
        editor.set_boundary("xmax", "convection", "12", repr(ambient))
        self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
        self.win.view.plane.setCurrentIndex(0)  # YZ: profile runs along X.

    def test_weak_wall_signed_power_and_export_share_an_analytical_solution(self):
        # k=2, L=0.5, h=12, A=0.25: series resistance per area
        # L/k + 1/h gives q_x=3Δ, convection=0.75Δ and mean=U+5Δ/8.
        measurements = {}
        for ambient, direction in product((300.0, 600.0), (0, 1, -1)):
            with self.subTest(ambient=ambient, direction=direction):
                delta = direction * 2.0**-16
                self._near_equilibrium_wall(ambient, delta)
                window, canvas = self.win, self.win.view.canvas
                canvas.probe_node(1, 1)
                profile, flux_csv = (self.directory / f"{name}-{ambient}-{direction}.csv"
                                     for name in ("line", "flux"))
                self.assertTrue(window.export_probe_to(profile))
                self.assertTrue(window.export_flux_to(flux_csv))
                with profile.open(newline="", encoding="ascii") as f:
                    rows = list(csv.DictReader(f))
                self.assertEqual(len(rows), 9)
                for i, row in enumerate(rows):
                    x, y, z, t = (float(row[k]) for k in ("x_m", "y_m", "z_m", "temperature_K"))
                    self.assertEqual((x, y, z), (i / 16, 0.5 / 3, 0.25))
                    self.assertAlmostEqual(t, ambient + delta*(1 - 1.5*x), delta=3e-12)
                with flux_csv.open(newline="", encoding="ascii") as f:
                    fluxes = [(float(r["qx_W_m2"]), float(r["qy_W_m2"]), float(r["qz_W_m2"]))
                              for r in csv.DictReader(f)]
                self.assertEqual(len(fluxes), 288)
                latest = dict(line.split() for line in window.study_output.decode("ascii").splitlines()[1:])
                convection, fixed = (float(latest[k]) for k in ("convection_out_W", "fixed_out_W"))
                mean = canvas.field.volume_average_kelvin
                expected_flux, expected_power = 3*delta, 0.75*delta
                if direction == 0:
                    self.assertTrue(all(row == (0.0, 0.0, 0.0) for row in fluxes))
                    self.assertEqual((mean, convection, fixed), (ambient, 0.0, 0.0))
                else:
                    self.assertLess(max(math.dist(f, (expected_flux, 0, 0)) for f in fluxes), 2e-10)
                    self.assertAlmostEqual(convection, expected_power, delta=5e-12)
                    self.assertAlmostEqual(fixed, -expected_power, delta=5e-12)
                    self.assertAlmostEqual(mean, ambient + 0.625*delta, delta=2e-12)
                measurements[ambient, direction] = convection
        for direction in (-1, 1):
            self.assertAlmostEqual(measurements[300, direction], measurements[600, direction], delta=5e-12)
        self.assertAlmostEqual(measurements[300, 1], -measurements[300, -1], delta=5e-12)

    def test_box_summary_and_clipboard_report_the_staged_cg_threshold(self):
        w = self.win
        fields = w.editor.fields
        for relative, absolute, basis in (("1e-8", "1e-15", "relative"),
                                          ("0", "1e-6", "absolute")):
            with self.subTest(basis=basis):
                fields["relative"].setText(relative)
                fields["absolute"].setText(absolute)
                self.assertTrue(self.wait_for_study(w.start_solve), w.console.toPlainText())
                data = dict(line.split() for line in w.study_output.decode("ascii").splitlines()[1:])
                initial, final = (float(data[k]) for k in ("initial_residual", "residual"))
                threshold = max(float(absolute), float(relative) * initial)
                self.assertGreater(int(data["iterations"]), 0)
                self.assertLessEqual(final, threshold)
                w.copy_summary_action.trigger()
                pattern = r"CG residual: ([0-9.e+\-]+) → ([0-9.e+\-]+) W · cutoff ([0-9.e+\-]+) W \(([^)]+)\)"
                for text in (w.summary.text(), self.app.clipboard().text()):
                    matched = re.search(pattern, text)
                    self.assertIsNotNone(matched, text)
                    self.assertEqual(matched[4], basis)
                    self.assertEqual(tuple(float(v) for v in matched.groups()[:3]),
                                     (initial, final, threshold))

        w.editor.set_boundary("xmin", "convection", "4", "300")
        w.editor.set_boundary("xmax", "convection", "12", "300")
        self.assertFalse(w.copy_summary_action.isEnabled())
        self.assertNotIn("CG residual:", w.summary.text())
        self.assertTrue(self.wait_for_study(w.start_solve), w.console.toPlainText())
        self.assertIn("CG residual: 0.0 → 0.0 W · cutoff 1e-06 W (absolute)", w.summary.text())
        self.assertNotIn("Warning: CG stopped before iterating", w.summary.text())

    def test_box_warns_after_cg_iterations_when_thermal_equations_remain_unbalanced(self):
        w = self.win
        fields = w.editor.fields
        warning = "Warning: the accepted CG result still has a large thermal residual."
        for relative, absolute, ny, basis, defect_high, free_high, cold, spread in (
            ("0.2", "1e-14", "3", "relative", True, True, 300., 1e-8),
            ("0.05", "1e-14", "2", "relative", False, True, 322.706, .01),
            ("1e-13", "5", "3", "absolute", True, True, 321.435, .01),
            ("1e-13", "1e-14", "3", "relative", False, False, 325., 1e-8),
        ):
            with self.subTest(relative=relative, absolute=absolute):
                fields["relative"].setText(relative)
                fields["absolute"].setText(absolute)
                fields["ny"].setText(ny)
                self.assertTrue(self.wait_for_study(w.start_solve), w.console.toPlainText())
                data = dict(line.split() for line in w.study_output.decode("ascii").splitlines()[1:])
                scale = max(abs(float(data[key])) for key in
                            ("generated_W", "neumann_out_W", "convection_out_W", "fixed_out_W"))
                self.assertGreater(int(data["iterations"]), 0)
                self.assertEqual(abs(float(data["balance_defect_W"])) > .01 * scale, defect_high)
                self.assertEqual(float(data["max_free_residual_W"]) > .01 * scale, free_high)
                self.assertAlmostEqual(float(data["min_K"]), cold, delta=spread)
                self.assertEqual("thermal residual warning" in w.statusBar().currentMessage(), free_high)
                w.copy_summary_action.trigger()
                for summary in (w.summary.text(), self.app.clipboard().text()):
                    first = summary.split("Warning:", 1)[-1].split("\n", 1)[0]
                    if free_high:
                        self.assertIn(warning, summary)
                        self.assertIn(f"lower the {basis} tolerance and re-solve", summary)
                        self.assertIn("maximum free-node residual", first)
                        self.assertEqual("global heat imbalance" in first, defect_high)
                    else:
                        self.assertNotIn(warning, summary)
                self.assertTrue(w.export_action.isEnabled())

    def test_box_residual_warning_uses_physical_faces_even_when_net_power_cancels(self):
        from toxal_desktop.app import _box_residual_warning

        data = dict(iterations=2, generated_W=0., neumann_out_W=0., convection_out_W=0.,
                    fixed_out_W=0., balance_defect_W=0., max_free_residual_W=2.)
        films = (("xmin", -100.), ("xmax", 100.))
        result = _box_residual_warning(data, (), films, "both")
        self.assertIn("maximum free-node residual 2 W", result)
        self.assertNotIn("global heat imbalance", result)
        self.assertIn("largest reported heat power, 100 W", result)
        self.assertIn("lower the absolute and relative tolerances", result)
        data["max_free_residual_W"] = 1.
        self.assertEqual(_box_residual_warning(data, (), films, "both"), "")
        data["max_free_residual_W"] = 2.
        self.assertEqual(_box_residual_warning(data, (), (), "both"), "")

    def test_zero_iteration_warning_distinguishes_unresolved_load_from_equilibrium(self):
        editor = self.win.editor
        editor.set_boundary("xmin", "convection", "0.0004", "360")
        editor.set_boundary("xmax", "convection", "0.0012", "300")
        for axis, value in (("x", "4"), ("y", "2"), ("z", "2")):
            editor.fields[f"n{axis}"].setText(value)
        editor.fields["ly"].setText("0.25")
        editor.fields["lz"].setText("0.125")
        editor.preconditioner.setCurrentText("ic0")
        editor.fields["relative"].setText("1e-13")
        warning = "Warning: CG stopped before iterating"
        q = 60 / (1 / 0.0004 + 0.5 / 2 + 1 / 0.0012)

        def solve():
            self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
            self.win.copy_summary_action.trigger()
            records = dict(line.split() for line in self.win.study_output.decode("ascii").splitlines()[1:])
            return records, self.win.summary.text(), self.app.clipboard().text()

        editor.fields["absolute"].setText("1")
        data, summary, copied = solve()
        self.assertEqual(self.win.result_state.text(), "Accepted result — see numerical warning")
        self.assertIn("Result status: Accepted result — see numerical warning", copied)
        self.assertEqual(data["iterations"], "0")
        self.assertGreater(float(data["initial_residual"]), 0)
        self.assertLess(abs(float(data["balance_defect_W"])), 1e-3)
        self.assertEqual(float(data["min_K"]), 300.)
        self.assertEqual(float(data["max_K"]), 300.)
        for target, text in (("visible", summary), ("copied", copied)):
            with self.subTest(case="loose", target=target):
                self.assertIn(warning, text)
                self.assertIn("lower the absolute tolerance and re-solve", text)
                self.assertIn(f"{float(data['initial_residual']):.4g}", text)

        editor.fields["absolute"].setText("1e-12")
        data, summary, copied = solve()
        self.assertEqual(self.win.result_state.text(), "Accepted result")
        self.assertGreater(int(data["iterations"]), 0)
        self.assertAlmostEqual(float(data["max_K"]), 360 - q / 0.0004, delta=2e-8)
        self.assertAlmostEqual(float(data["min_K"]), 300 + q / 0.0012, delta=2e-8)
        self.assertNotIn(warning, summary)
        self.assertNotIn(warning, copied)

        editor.set_boundary("xmin", "convection", "0.0004", "300")
        data, summary, copied = solve()
        self.assertEqual(data["iterations"], "0")
        self.assertEqual(float(data["initial_residual"]), 0)
        self.assertEqual(float(data["min_K"]), 300.)
        self.assertEqual(float(data["max_K"]), 300.)
        self.assertNotIn(warning, summary)
        self.assertNotIn(warning, copied)

    def test_probe_and_summary_do_not_round_subnanokelvin_gradient_to_equilibrium(self):
        for direction in (1, -1):
            with self.subTest(direction=direction):
                ambient, delta = 600.0, direction * 2.0**-31
                self._near_equilibrium_wall(ambient, delta)
                view = self.win.view
                self.assertGreater(view.canvas.high, view.canvas.low)
                self.assertEqual(f"{view.canvas.high:.12g}", f"{view.canvas.low:.12g}")
                profile = self.directory / f"weak-{direction}.csv"
                view.canvas.probe_node(1, 1)
                self.assertTrue(self.win.export_probe_to(profile))
                with profile.open(newline="", encoding="ascii") as f:
                    exact = [float(row["temperature_K"]) for row in csv.DictReader(f)]
                displayed = []
                view.track_probe.setChecked(True)
                for position in (0, 4, 8):
                    view.slider.setValue(position)
                    displayed.append(float(view.probe.text().split()[-2]))
                with self.subTest(readout="probe"):
                    self.assertEqual(displayed, [exact[k] for k in (0, 4, 8)])
                    self.assertEqual(len(set(displayed)), 3)
                title = "Volume-average temperature "
                self.win.copy_summary_action.trigger()
                reported = next(line for line in self.app.clipboard().text().splitlines() if line.startswith(title))
                measured = float(reported.removeprefix(title).removesuffix(" K"))
                with self.subTest(readout="mean"):
                    self.assertNotEqual(measured, ambient)
                    self.assertEqual(measured, view.canvas.field.volume_average_kelvin)
                    self.assertAlmostEqual(measured, ambient + 0.625*delta, delta=3e-13)

    def test_slice_area_mean_follows_actual_tetrahedral_faces_and_not_nodes(self):
        editor = self.win.editor
        for axis, cells in zip("xyz", (4, 6, 8), strict=True):
            editor.fields[f"n{axis}"].setText(str(cells))
        for axis, length in zip("xyz", ("0.5", "0.75", "0.375"), strict=True):
            editor.fields[f"l{axis}"].setText(length)
        editor.fields["source"].setText("240")
        for axis in "xyz":
            for end in ("min", "max"):
                editor.set_boundary(axis + end, "temperature", "300")
        self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
        canvas = self.win.view.canvas
        vtk = self.win.vtk.read_text(encoding="ascii").splitlines()
        p_record = next(i for i, line in enumerate(vtk) if line.startswith("POINTS "))
        c_record = next(i for i, line in enumerate(vtk) if line.startswith("CELLS "))
        nodes, cells = (int(vtk[i].split()[1]) for i in (p_record, c_record))
        xyz = [tuple(map(float, row.split())) for row in vtk[p_record+1:p_record+1+nodes]]
        tetra = [tuple(map(int, row.split()[1:])) for row in vtk[c_record+1:c_record+1+cells]]
        t_record = vtk.index("LOOKUP_TABLE default")
        kelvin = [float(line) for line in vtk[t_record+1:t_record+1+nodes]]
        seen = []
        for axis in range(3):
            self.win.view.plane.setCurrentIndex(axis)
            across, up = [i for i in range(3) if i != axis]
            for level in (0, 1, self.win.view.slider.maximum() // 2, self.win.view.slider.maximum()):
                with self.subTest(axis=axis, level=level):
                    self.win.view.slider.setValue(level)
                    coordinate = canvas.field.axes[axis][level]
                    patches = {}
                    for c in tetra:
                        # Interior faces occur twice across the section.
                        matching = tuple(sorted(i for i in c if xyz[i][axis] == coordinate))
                        if len(matching) != 3 or matching in patches:
                            continue
                        a, b, c = (xyz[i] for i in matching)
                        da = abs((b[across]-a[across]) * (c[up]-a[up])
                                 - (b[up]-a[up]) * (c[across]-a[across])) / 2
                        patches[matching] = da
                    total = math.fsum(patches.values())
                    exact = math.fsum(da * math.fsum(kelvin[i] for i in face) / 3
                                      for face, da in patches.items()) / total
                    text = self.win.view.slice_mean.text()
                    self.assertTrue(self.win.view.slice_mean.isVisible())
                    self.assertTrue(text.startswith("Slice area-average: "))
                    reported = float(text.removeprefix("Slice area-average: ").removesuffix(" K"))
                    self.assertAlmostEqual(reported, exact, delta=6e-10)
                    node_values = [t for t, point in zip(kelvin, xyz) if point[axis] == coordinate]
                    node_average = math.fsum(node_values) / len(node_values)
                    seen.append(abs(reported - node_average))
                    if level in (0, self.win.view.slider.maximum()):
                        self.assertEqual(reported, 300.)
                    else:
                        self.assertGreater(reported, 300.)
        self.assertGreater(max(seen), 0.05)
        editor.fields["source"].setText("480")
        self.assertTrue(self.win.view.slice_mean.isHidden())

    def test_revisiting_box_slice_reuses_mean_only_for_the_current_field(self):
        view = self.win.view
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        first = view.canvas.field
        view.plane.setCurrentIndex(0)
        with patch.object(first, "slice_area_average", wraps=first.slice_area_average) as measured:
            view.slider.setValue(0)
            old = view.slice_mean.text()
            view.slider.setValue(view.slider.maximum())
            other = view.slice_mean.text()
            view.slider.setValue(0)
            self.assertEqual(view.slice_mean.text(), old)
            self.assertNotEqual(old, other)
            self.assertEqual(measured.call_args_list.count(unittest.mock.call(0, 0)), 1)
            view.plane.setCurrentIndex(1)
            view.slider.setValue(0)
            self.assertEqual(measured.call_args_list.count(unittest.mock.call(1, 0)), 1)
        self.win.editor.set_boundary("xmin", "temperature", "425")
        self.assertTrue(view.slice_mean.isHidden())
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        self.assertIsNot(view.canvas.field, first)
        view.plane.setCurrentIndex(0)
        view.slider.setValue(0)
        self.assertEqual(view.slice_mean.text(), "Slice area-average: 425 K")

    def test_box_mean_cache_evicts_old_planes_without_reusing_values(self):
        view = self.win.view
        side = tuple(float(i) for i in range(70))
        field = NodalField([side, (0., 1.), (0., 1.)],
                           array("d", [300.0 + x for _ in range(4) for x in side]))
        view.set_field(field)
        view.plane.setCurrentIndex(0)
        with patch.object(field, "slice_area_average", wraps=field.slice_area_average) as measured:
            for level in range(70):
                view.slider.setValue(level)
                self.assertEqual(view.slice_mean.text(), f"Slice area-average: {300 + level} K")
            view.slider.setValue(68)
            self.assertEqual(measured.call_args_list.count(unittest.mock.call(0, 68)), 1)
            view.slider.setValue(0)
            self.assertEqual(measured.call_args_list.count(unittest.mock.call(0, 0)), 2)
            self.assertEqual(view.slice_mean.text(), "Slice area-average: 300 K")

    def test_slice_area_mean_respects_diagonal_and_actual_area(self):
        # In this nonuniform 3x2 plane, only the common bottom-middle
        # vertex is hot. It is on the short rectangle's off-diagonal
        # triangle once and the wide rectangle's diagonal twice.
        field = NodalField([(0., 1., 4.), (0., 2.), (0., 1.)],
                           array("d", (300., 360., 300., 300., 300., 300.) + (300.,) * 6))
        self.assertAlmostEqual(field.slice_area_average(2, 0), 317.5, delta=2e-13)
        self.assertEqual(field.slice_area_average(2, 1), 300.)
        for invalid in ((3, 0), (2, -1), (2, 2)):
            with self.subTest(slice=invalid), self.assertRaises(ValueError):
                field.slice_area_average(*invalid)

    def test_find_box_extremum_selects_actual_node_on_each_plane(self):
        win, view = self.win, self.win.view
        self.assertFalse(win.find_hottest_action.isEnabled())
        self.assertFalse(win.find_coldest_action.isEnabled())
        editor = win.editor
        for axis, cells, length in zip("xyz", ("4", "6", "8"), ("0.5", "0.75", "0.375"), strict=True):
            editor.fields[f"n{axis}"].setText(cells)
            editor.fields[f"l{axis}"].setText(length)
            for end in ("min", "max"):
                editor.set_boundary(axis + end, "temperature", "300")
        editor.fields["source"].setText("240")
        self.assertTrue(self.wait_for_study(win.start_solve), win.console.toPlainText())
        self.assertTrue(win.find_hottest_action.isEnabled())
        self.assertTrue(win.find_coldest_action.isEnabled())
        before = win.vtk.read_bytes()
        # Independent references: with equal fixed faces and symmetric source,
        # this even mesh has a unique center maximum and 300 K on its edges.
        center = (0.25, 0.375, 0.1875)
        center_i = (2, 3, 4)
        canvas = view.canvas
        self.assertGreater(max(canvas.field.values), 300.)
        view.track_probe.setChecked(True)
        for normal in range(3):
            view.plane.setCurrentIndex(normal)
            for hot in (True, False, True):
                with self.subTest(normal=normal, hot=hot):
                    # Start on a different slice and an unrelated probe.
                    view.slider.setValue(view.slider.maximum())
                    canvas.probe_node(1, 1)
                    (win.find_hottest_action if hot else win.find_coldest_action).trigger()
                    self.assertEqual(view.plane.currentIndex(), normal)
                    self.assertEqual(view.slider.value(), center_i[normal] if hot else 0)
                    self.assertTrue(view.copy_probe.isEnabled())
                    self.assertTrue(win.probe_export_action.isEnabled())
                    view.copy_probe.click()
                    xyz_t = tuple(map(float, self.app.clipboard().text().splitlines()[-1].split(",")))
                    self.assertEqual(xyz_t[:3], center if hot else (0., 0., 0.))
                    self.assertEqual(xyz_t[3], max(canvas.field.values) if hot else 300.)
        self.assertEqual(win.vtk.read_bytes(), before)

    def test_find_box_extrema_reselects_tied_node_after_model_edit(self):
        win, view = self.win, self.win.view
        self._near_equilibrium_wall(300., 5.)
        win.find_hottest_action.trigger()
        self.assertEqual(view.slider.value(), 0)
        self.assertIsNotNone(view.canvas.selected)
        win.editor.set_boundary("xmin", "temperature", "300")
        self.assertFalse(win.find_hottest_action.isEnabled())
        self.assertFalse(win.find_coldest_action.isEnabled())
        self.assertIsNone(view.canvas.selected)
        self.assertTrue(self.wait_for_study(win.start_solve), win.console.toPlainText())
        for action in (win.find_coldest_action, win.find_hottest_action):
            with self.subTest(action=action.text()):
                view.slider.setValue(view.slider.maximum())
                action.trigger()
                self.assertEqual(view.slider.value(), 0)
                self.assertEqual(view.canvas.selected, (0, 0))
                view.copy_probe.click()
                copied = self.app.clipboard().text().splitlines()[-1].split(",")
                self.assertEqual(tuple(map(float, copied)), (0., 0., 0., 300.))

    def test_box_probe_line_exports_all_solved_nodes_on_each_axis(self):
        self.win.editor.fields["ly"].setText("0.1234567891234567")
        self.assertFalse(self.win.probe_export_action.isEnabled())
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        self.assertFalse(self.win.probe_export_action.isEnabled())
        view = self.win.view
        for normal in range(3):
            with self.subTest(normal=normal):
                view.plane.setCurrentIndex(normal)
                view.canvas.probe_node(2, 1)
                self.assertTrue(self.win.probe_export_action.isEnabled())
                out = self.directory / f"line-{normal}.csv"
                with patch.object(QFileDialog, "getSaveFileName", return_value=(str(out), "")) as dialog:
                    self.win.probe_export_action.trigger()
                self.assertIn(f"probe-{'xyz'[normal]}-u002-v001.csv", dialog.call_args.args[2])
                header, *rows = out.read_text(encoding="ascii").splitlines()
                self.assertEqual(header, "x_m,y_m,z_m,temperature_K")
                self.assertEqual(len(rows), view.slider.maximum() + 1)
                for level, row in enumerate(rows):
                    view.slider.setValue(level)
                    slice_path = self.directory / f"slice-{normal}-{level}.csv"
                    self.assertTrue(self.win.export_slice_to(slice_path))
                    self.assertEqual(row, slice_path.read_text().splitlines()[1 + view.canvas.w + 2])
                    x, _, _, temperature = map(float, row.split(","))
                    self.assertAlmostEqual(temperature, 400.0 - 150.0*x, places=5)

    def test_box_probe_line_rejects_changed_selection_and_preserves_project(self):
        original = self.directory / "wall.toxal"
        self.assertTrue(self.win.save_to(original))
        saved = original.read_bytes()
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        vtk = self.win.vtk.read_bytes()
        view = self.win.view
        view.canvas.probe_node(2, 1)
        self.assertFalse(self.win.export_probe_to(original))
        self.assertFalse(self.win.export_probe_to(self.win.vtk))
        self.assertEqual(self.win.vtk.read_bytes(), vtk)
        for change in ("move", "edit"):
            out = self.directory / f"existing-{change}.csv"
            out.write_text("previous export\n")
            view.canvas.probe_node(2, 1)
            def alter(*_args):
                if change == "move":
                    view.canvas.probe_node(1, 1)
                else:
                    self.win.editor.fields["k"].setText("3")
                return str(out), ""
            with patch.object(QFileDialog, "getSaveFileName", side_effect=alter):
                self.win.probe_export_action.trigger()
            self.assertIn("Probe or solved field changed", self.win.statusBar().currentMessage())
            self.assertEqual(out.read_text(), "previous export\n")
        self.assertEqual(original.read_bytes(), saved)
        self.assertFalse(self.win.probe_export_action.isEnabled())
        self.assertFalse(self.win.export_probe_to(self.directory / "no-result.csv"))

    def test_box_probe_copy_matches_exact_exported_node_on_all_planes(self):
        self.win.editor.fields["ly"].setText("0.1234567891234567")
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        view = self.win.view
        clipboard = self.app.clipboard()
        for normal in range(3):
            with self.subTest(normal=normal):
                view.plane.setCurrentIndex(normal)
                view.slider.setValue(1)
                view.canvas.probe_node(2, 1)
                dest = self.directory / f"probe-{normal}.csv"
                self.assertTrue(self.win.export_slice_to(dest))
                rows = dest.read_text(encoding="ascii").splitlines()
                row = rows[1 + view.canvas.w + 2]
                clipboard.setText("not copied")
                if normal == 0:
                    QTest.keyClick(view.canvas, Qt.Key.Key_C, Qt.KeyboardModifier.ControlModifier)
                else:
                    self.assertTrue(view.copy_probe.isEnabled())
                    QTest.mouseClick(view.copy_probe, Qt.MouseButton.LeftButton)
                self.assertEqual(clipboard.text(), row)
                self.assertTrue(any(len(value.split(".")[-1]) > 7 for value in row.split(",")[:3]))

    def test_box_probe_copy_never_reuses_old_node_after_moving_or_editing(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        view = self.win.view
        clipboard = self.app.clipboard()
        view.canvas.probe_node(1, 1)
        QTest.mouseClick(view.copy_probe, Qt.MouseButton.LeftButton)
        first = clipboard.text()
        view.track_probe.setChecked(True)
        view.slider.setValue(view.slider.value() + 1)
        QTest.mouseClick(view.copy_probe, Qt.MouseButton.LeftButton)
        self.assertNotEqual(clipboard.text(), first)
        view.plane.setCurrentIndex(0)
        self.assertFalse(view.copy_probe.isEnabled())
        clipboard.setText("keep existing data")
        QTest.keyClick(view.canvas, Qt.Key.Key_C, Qt.KeyboardModifier.ControlModifier)
        self.assertEqual(clipboard.text(), "keep existing data")
        view.canvas.probe_node(1, 1)
        self.assertTrue(view.copy_probe.isEnabled())
        self.win.editor.fields["k"].setText("3")
        self.assertFalse(view.copy_probe.isEnabled())
        QTest.keyClick(view.canvas, Qt.Key.Key_C, Qt.KeyboardModifier.ControlModifier)
        self.assertEqual(clipboard.text(), "keep existing data")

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

    def test_track_probe_reads_same_in_plane_node_across_slices(self):
        view = self.win.view
        self.assertFalse(view.track_probe.isEnabled())
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        self.assertTrue(view.track_probe.isEnabled())
        self.assertFalse(view.track_probe.isChecked())
        view.plane.setCurrentIndex(0)
        view.slider.setValue(0)
        view.canvas.probe_node(1, 2)
        self.assertAlmostEqual(float(view.probe.text().split()[-2]), 400.0)
        QTest.mouseClick(view.track_probe, Qt.MouseButton.LeftButton,
                         pos=QPoint(8, view.track_probe.height() // 2))
        self.assertTrue(view.track_probe.isChecked())
        view.slider.setValue(view.slider.maximum())
        self.assertEqual(view.canvas.selected, (1, 2))
        self.assertIn("(0.5, 0.1666667, 0.5)", view.probe.text())
        self.assertAlmostEqual(float(view.probe.text().split()[-2]), 325.0)
        view.plane.setCurrentIndex(2)
        self.assertIsNone(view.canvas.selected)
        self.win.editor.fields["nx"].setText("6")
        self.assertFalse(view.track_probe.isEnabled())

    def test_box_exports_refuse_different_study_after_filename_was_chosen(self):
        w = self.win
        for action, extension in ((w.export_action, ".vtk"), (w.slice_export_action, ".csv"),
                                  (w.flux_export_action, ".csv"), (w.bundle_action, ".zip")):
            with self.subTest(action=action.text()):
                w.editor.set_boundary("xmin", "temperature", "400")
                self.assertTrue(self.wait_for_study(w.start_solve))
                old = w.view.canvas.field
                preexisting = self.directory / f"chosen{extension}"
                preexisting.write_bytes(b"prior output")
                def save_picker(*_args):
                    # Same geometry and project/study IDs, but new physical data.
                    w.editor.set_boundary("xmin", "temperature", "425")
                    self.assertTrue(self.wait_for_study(w.start_solve))
                    self.assertIsNot(w.view.canvas.field, old)
                    return str(preexisting), ""
                with patch.object(QFileDialog, "getSaveFileName", side_effect=save_picker):
                    action.trigger()
                if w.flux_job is not None:  # Drain the original buggy implementation.
                    self.wait_for_flux(lambda: None)
                self.assertEqual(preexisting.read_bytes(), b"prior output")
                self.assertIn("Solved field changed", w.statusBar().currentMessage())
                self.assertTrue(action.isEnabled())
                self.assertEqual(max(w.view.canvas.field.values), 425.0)

    def test_visible_slice_export_checks_plane_after_extension_confirmation(self):
        w = self.win
        self.assertTrue(self.wait_for_study(w.start_solve))
        for change in ("level", "plane"):
            with self.subTest(change=change):
                w.view.plane.setCurrentIndex(0)
                w.view.slider.setValue(2)
                target = self.directory / f"{change}.csv"
                target.write_bytes(b"original slice")
                def confirm(*_args):
                    if change == "level":
                        w.view.slider.setValue(3)
                    else:
                        w.view.plane.setCurrentIndex(1)
                    return QMessageBox.StandardButton.Yes
                with (patch.object(QFileDialog, "getSaveFileName", return_value=(str(target.with_suffix("")), "")),
                      patch.object(QMessageBox, "question", side_effect=confirm)):
                    w.slice_export_action.trigger()
                self.assertEqual(target.read_bytes(), b"original slice")
                self.assertIn("Selected slice changed", w.statusBar().currentMessage())
                with patch.object(QFileDialog, "getSaveFileName", return_value=(str(target), "")):
                    w.slice_export_action.trigger()
                raw = target.read_text().splitlines()
                self.assertEqual(raw[0], "x_m,y_m,z_m,temperature_K")
                normal, level = w.view.canvas.normal, w.view.canvas.level
                self.assertEqual({float(r.split(",")[normal]) for r in raw[1:]},
                                 {w.view.canvas.field.axes[normal][level]})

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

    def test_suffix_confirmation_leaves_replaced_exports_untouched(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        accepted = self.win.view.canvas.field
        for action, suffix in ((self.win.export_action, ".vtk"),
                               (self.win.slice_export_action, ".csv"),
                               (self.win.slice_image_action, ".png"),
                               (self.win.bundle_action, ".zip")):
            with self.subTest(suffix=suffix):
                requested = self.directory / ("report" + suffix[1:])
                destination = requested.with_suffix(suffix)
                destination.write_bytes(b"original report")
                replacement = self.directory / "new-result"
                replacement.write_bytes(b"externally replaced report")

                def replace_then_confirm(*_args):
                    replacement.replace(destination)
                    return QMessageBox.StandardButton.Yes

                with (patch.object(QFileDialog, "getSaveFileName", return_value=(str(requested), "")),
                      patch.object(QMessageBox, "question", side_effect=replace_then_confirm) as confirm):
                    action.trigger()
                confirm.assert_called_once()
                self.assertEqual(destination.read_bytes(), b"externally replaced report")
                self.assertIs(self.win.view.canvas.field, accepted)
                self.assertIn("Destination changed", self.win.statusBar().currentMessage())
                with (patch.object(QFileDialog, "getSaveFileName", return_value=(str(requested), "")),
                      patch.object(QMessageBox, "question", return_value=QMessageBox.StandardButton.Yes)):
                    action.trigger()
                self.assertNotEqual(destination.read_bytes(), b"externally replaced report")

    def test_suffix_confirmation_does_not_recreate_deleted_project(self):
        requested = self.directory / "existing"
        destination = requested.with_suffix(".toxal")
        destination.write_bytes(b"preserved project")
        original_path = self.win.path

        def delete_then_confirm(*_args):
            destination.unlink()
            return QMessageBox.StandardButton.Yes

        with (patch.object(QFileDialog, "getSaveFileName", return_value=(str(requested), "")),
              patch.object(QMessageBox, "question", side_effect=delete_then_confirm) as confirm):
            self.assertFalse(self.win.save_as())
        confirm.assert_called_once()
        self.assertFalse(destination.exists())
        self.assertEqual(self.win.path, original_path)
        self.assertIn("Destination changed", self.win.statusBar().currentMessage())
        with (patch.object(QFileDialog, "getSaveFileName", return_value=(str(requested), "")),
              patch.object(QMessageBox, "question") as unnecessary_prompt):
            self.assertTrue(self.win.save_as())
        unnecessary_prompt.assert_not_called()
        self.assertEqual(self.win.path, destination)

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
            self.assertEqual((manifest["format"], manifest["version"]), ("toxal.study-bundle", 2))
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

    def test_box_bundle_retains_solver_used_not_later_selection(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        expected = hashlib.sha256(Path(RUNNER).read_bytes()).hexdigest()
        self.win.runner = str(self.directory / "not-the-used-runner")
        bundle = self.directory / "fingerprinted.zip"
        self.assertTrue(self.win.export_bundle_to(bundle))
        with ZipFile(bundle) as archive:
            manifest = json.loads(archive.read("manifest.json"))
        self.assertEqual(manifest["version"], 2)
        self.assertEqual(manifest["runner_sha256"], expected)
        self.assertNotIn(str(Path(RUNNER).parent), json.dumps(manifest))

    def test_box_bundle_labels_different_binary_replay_without_weakening_exactness(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        bundle = self.directory / "fingerprinted.zip"
        self.assertTrue(self.win.export_bundle_to(bundle))
        with ZipFile(bundle) as archive:
            members = {name: archive.read(name) for name in archive.namelist()}
        manifest = json.loads(members["manifest.json"])
        other = self.directory / "other-solver.zip"
        manifest["runner_sha256"] = "a" * 64

        def write_variant(path, m, summary):
            m["entries"]["solver-result.txt"] = {
                "bytes": len(summary), "sha256": hashlib.sha256(summary).hexdigest()}
            with ZipFile(path, "w") as archive:
                for name, payload in {**members, "manifest.json": json.dumps(m),
                                       "solver-result.txt": summary}.items():
                    archive.writestr(name, payload)

        def replay(path, runner):
            return subprocess.run([sys.executable, "-m", "toxal_desktop.study_bundle",
                                   str(path), "--runner", str(runner)],
                                  capture_output=True, text=True, check=False, timeout=30)

        cloned_runner = self.directory / Path(RUNNER).name
        shutil.copy2(RUNNER, cloned_runner)
        copied = replay(bundle, cloned_runner)
        self.assertEqual(copied.returncode, 0, copied.stderr)
        write_variant(other, manifest, members["solver-result.txt"])
        self.assertEqual(replay(other, RUNNER).returncode, 0)
        write_variant(other, manifest, members["solver-result.txt"] + b"drift\n")
        failed = replay(other, RUNNER)
        self.assertEqual(failed.returncode, 1, failed.stderr)
        self.assertIn("different binary", failed.stderr)
        self.assertIn("Solver summary differs", failed.stderr)

    def test_box_bundle_strict_replay_requires_recorded_solver_bytes(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        bundle = self.directory / "strict.zip"
        self.assertTrue(self.win.export_bundle_to(bundle))
        with ZipFile(bundle) as archive:
            members = {name: archive.read(name) for name in archive.namelist()}

        different = self.directory / "changed.zip"
        legacy = self.directory / "legacy.zip"
        for path, legacy_manifest in ((different, False), (legacy, True)):
            manifest = json.loads(members["manifest.json"])
            if legacy_manifest:
                manifest["version"] = 1
                del manifest["runner_sha256"]
            else:
                manifest["runner_sha256"] = "a" * 64
            with ZipFile(path, "w") as archive:
                for name, data in {**members, "manifest.json": json.dumps(manifest)}.items():
                    archive.writestr(name, data)

        def call(path, *flags):
            return subprocess.run([sys.executable, "-m", "toxal_desktop.study_bundle",
                                   str(path), *flags, "--json"],
                                  capture_output=True, text=True, check=False, timeout=30)

        copied = self.directory / Path(RUNNER).name
        shutil.copy2(RUNNER, copied)
        same = call(bundle, "--runner", str(copied), "--require-same-runner")
        self.assertEqual(same.returncode, 0, same.stderr)
        self.assertTrue(json.loads(same.stdout)["runner_fingerprint_verified"])
        for path, reason in ((different, "differs"), (legacy, "no archived solver fingerprint")):
            with self.subTest(path=path):
                # Default exact output replay still accepts either archive.
                permissive = call(path, "--runner", RUNNER)
                self.assertEqual(permissive.returncode, 0, permissive.stderr)
                result = call(path, "--runner", RUNNER, "--require-same-runner")
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertIn(reason, json.loads(result.stdout)["error"])
        # A trusted but non-executable local file with other bytes is rejected
        # by the fingerprint check, not a failed process launch.
        never_run = self.directory / "different-runner"
        never_run.write_bytes(b"not the archived executable")
        before_launch = call(bundle, "--runner", str(never_run), "--require-same-runner")
        self.assertEqual(before_launch.returncode, 1)
        self.assertIn("differs", json.loads(before_launch.stdout)["error"])
        invalid = call(bundle, "--require-same-runner")
        self.assertEqual(invalid.returncode, 2)
        self.assertIn("requires --runner", invalid.stderr)

        # The real solve runs; model an installer changing executable bytes
        # between the two fingerprint observations without replacing the runner.
        from toxal_desktop import study_bundle
        actual = hashlib.sha256(Path(RUNNER).read_bytes()).hexdigest()
        with patch.object(study_bundle, "solver_fingerprint", side_effect=[actual, "b" * 64]):
            with self.assertRaisesRegex(ValueError, "changed during replay"):
                study_bundle.replay(bundle, RUNNER, require_same_runner=True)

    def test_box_rejects_changed_solver_without_replacing_accepted_study(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        old_field = self.win.vtk
        saved_hash = hashlib.sha256(Path(RUNNER).read_bytes()).hexdigest()
        # Model an installer replacing the executable just as the native
        # process ends. The actual solve still uses the genuine runner.
        observed_hashes = [saved_hash, "a" * 64]
        with patch("toxal_desktop.app.solver_fingerprint",
                   side_effect=observed_hashes, create=True):
            self.assertFalse(self.wait_for_study(self.win.start_solve))
        self.assertEqual(self.win.vtk, old_field)
        self.assertIn("Solver executable changed", self.win.console.toPlainText())
        bundle = self.directory / "previous.zip"
        self.assertTrue(self.win.export_bundle_to(bundle))
        with ZipFile(bundle) as archive:
            self.assertEqual(json.loads(archive.read("manifest.json"))["runner_sha256"], saved_hash)

    def test_box_bundle_legacy_manifest_still_replays(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        bundle = self.directory / "new.zip"
        self.assertTrue(self.win.export_bundle_to(bundle))
        with ZipFile(bundle) as archive:
            members = {name: archive.read(name) for name in archive.namelist()}
        manifest = json.loads(members["manifest.json"])
        manifest["version"] = 1
        manifest.pop("runner_sha256", None)
        legacy = self.directory / "legacy.zip"
        with ZipFile(legacy, "w") as archive:
            for name, payload in {**members, "manifest.json": json.dumps(manifest)}.items():
                archive.writestr(name, payload)
        result = subprocess.run([sys.executable, "-m", "toxal_desktop.study_bundle",
                                 str(legacy), "--runner", RUNNER],
                                capture_output=True, text=True, check=False, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Exact replay", result.stdout)

    def test_box_bundle_recovers_exact_vtk_without_using_solver(self):
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        bundle = self.directory / "original.zip"
        self.assertTrue(self.win.export_bundle_to(bundle))
        original = self.win.vtk.read_bytes()
        archive_bytes = bundle.read_bytes()
        target = self.directory / "restored – دراسة.VTK"
        args = [sys.executable, "-m", "toxal_desktop.study_bundle", str(bundle),
                "--restore-vtk", str(target), "--json"]
        result = subprocess.run(args, capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(target.read_bytes(), original)
        self.assertEqual(json.loads(result.stdout), {
            "schema_version": 1, "mode": "restore_vtk", "ok": True,
            "vtk_sha256": hashlib.sha256(original).hexdigest(),
        })
        target.write_bytes(b"existing result")
        result = subprocess.run(args, capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn("already exists", json.loads(result.stdout)["error"])
        self.assertEqual(target.read_bytes(), b"existing result")

        for entry in ("project.toxal", "solution.vtk", "solver-result.txt"):
            with self.subTest(entry=entry):
                corrupt = self.directory / (entry + ".zip")
                with ZipFile(bundle) as source, ZipFile(corrupt, "w") as out:
                    for name in source.namelist():
                        payload = source.read(name)
                        out.writestr(name, bytes([payload[0] ^ 1]) + payload[1:] if name == entry else payload)
                missing = self.directory / (entry + ".vtk")
                result = subprocess.run([*args[:3], str(corrupt), "--restore-vtk", str(missing), "--json"],
                                        capture_output=True, text=True, timeout=30)
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertIn(entry, json.loads(result.stdout)["error"])
                self.assertFalse(missing.exists())
        legacy = self.directory / "legacy.zip"
        with ZipFile(bundle) as source, ZipFile(legacy, "w") as output:
            for name in source.namelist():
                payload = source.read(name)
                if name == "manifest.json":
                    manifest = json.loads(payload)
                    manifest["version"] = 1
                    del manifest["runner_sha256"]
                    payload = json.dumps(manifest).encode()
                output.writestr(name, payload)
        old_target = self.directory / "legacy.vtk"
        result = subprocess.run([*args[:3], str(legacy), "--restore-vtk", str(old_target)],
                                capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(old_target.read_bytes(), original)
        self.assertIn("Solver not run", result.stdout)
        wrong = self.directory / "wrong.toxal"
        result = subprocess.run([*args[:5], str(wrong), "--json"],
                                capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn(".vtk extension", json.loads(result.stdout)["error"])
        self.assertFalse(wrong.exists())
        self.assertEqual(bundle.read_bytes(), archive_bytes)
        self.assertEqual(list(self.directory.glob(".toxal-restore-*")), [])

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

    def test_balanced_summary_must_match_staged_prescribed_outward_power(self):
        # Rectangular box: +16 W/m² on Y spans X×Z, and -12 on Z spans X×Y.
        for key, value in (("lx", "0.25"), ("ly", "0.5"), ("lz", "1.25")):
            self.win.editor.fields[key].setText(value)
        self.win.editor.set_boundary("ymin", "outward_flux", "16")
        self.win.editor.set_boundary("zmin", "outward_flux", "-12")
        self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
        original, accepted = self.win.study_output, self.win.vtk
        records = dict(line.split() for line in original.decode("ascii").splitlines()[1:])
        self.assertAlmostEqual(float(records["neumann_out_W"]), 3.5)
        records["neumann_out_W"] = "-3.5"
        records["fixed_out_W"] = str(float(records["fixed_out_W"]) + 7.0)
        wrong = ("TOXAL_RESULT 1\n" + "".join(
            f"{k} {v}\n" for k, v in records.items())).encode("ascii")

        class WrongNeumannProcess(QProcess):
            def setProgram(self, _program):
                super().setProgram(sys.executable)

            def setArguments(self, arguments):
                super().setArguments([
                    "-c", "import shutil, sys; shutil.copyfile(sys.argv[1], sys.argv[2]); "
                    "sys.stdout.buffer.write(" + repr(wrong) + ")",
                    str(accepted), arguments[-1],
                ])

        with patch("toxal_desktop.app.QProcess", WrongNeumannProcess):
            self.assertFalse(self.wait_for_study(self.win.start_solve))
        self.assertIn("staged prescribed flux", self.win.statusBar().currentMessage())
        self.assertEqual(self.win.study_output, original)
        self.assertEqual(self.win.vtk, accepted)
        self.assertTrue(self.win.export_action.isEnabled())

        # Different faces with equal signed powers cancel; valid zero is accepted.
        self.win.editor.set_boundary("zmin", "outward_flux", "-40")
        self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
        records = dict(line.split() for line in self.win.study_output.decode("ascii").splitlines()[1:])
        self.assertAlmostEqual(float(records["neumann_out_W"]), 0.0)

    def test_balanced_summary_must_match_convective_power_of_box_field(self):
        for key, value in (("lx", "0.25"), ("ly", "0.5"), ("lz", "1.25"),
                           ("nx", "3"), ("ny", "5"), ("nz", "7")):
            self.win.editor.fields[key].setText(value)
        self.win.editor.set_boundary("xmax", "insulated")
        self.win.editor.set_boundary("ymin", "convection", "6", "295")
        self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
        original, accepted = self.win.study_output, self.win.vtk
        records = dict(line.split() for line in original.decode("ascii").splitlines()[1:])
        actual = float(records["convection_out_W"])
        self.assertGreater(actual, 0.0)
        records["convection_out_W"] = str(-actual)
        records["fixed_out_W"] = str(float(records["fixed_out_W"]) + 2 * actual)
        wrong = ("TOXAL_RESULT 1\n" + "".join(
            f"{k} {v}\n" for k, v in records.items())).encode("ascii")

        class WrongConvectionProcess(QProcess):
            def setProgram(self, _program):
                super().setProgram(sys.executable)

            def setArguments(self, arguments):
                super().setArguments([
                    "-c", "import shutil, sys; shutil.copyfile(sys.argv[1], sys.argv[2]); "
                    "sys.stdout.buffer.write(" + repr(wrong) + ")",
                    str(accepted), arguments[-1],
                ])

        with patch("toxal_desktop.app.QProcess", WrongConvectionProcess):
            self.assertFalse(self.wait_for_study(self.win.start_solve))
        self.assertIn("convective power", self.win.statusBar().currentMessage())
        self.assertEqual(self.win.study_output, original)
        self.assertEqual(self.win.vtk, accepted)
        self.assertTrue(self.win.export_action.isEnabled())

        # Native controls exercise both a warm ambient and exact zero transfer.
        self.win.editor.set_boundary("ymin", "convection", "6", "460")
        self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
        records = dict(line.split() for line in self.win.study_output.decode("ascii").splitlines()[1:])
        self.assertLess(float(records["convection_out_W"]), 0.0)
        self.win.editor.set_boundary("ymin", "insulated")
        self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
        records = dict(line.split() for line in self.win.study_output.decode("ascii").splitlines()[1:])
        self.assertEqual(float(records["convection_out_W"]), 0.0)

    def test_box_flux_must_follow_staged_conductivity_and_cell_temperature(self):
        # Source and anisotropy generate a nonuniform vector field. Changing
        # just the VTK vectors leaves the result summary and nodal field intact.
        editor = self.win.editor
        editor.fields["source"].setText("35")
        editor.material_mode.setCurrentIndex(editor.material_mode.findData("anisotropic"))
        for alteration in ("swap", "reverse"):
            with self.subTest(alteration=alteration):
                self.assertTrue(self.wait_for_study(self.win.start_solve))
                accepted = self.win.vtk
                summary = self.win.study_output
                rows = accepted.read_text(encoding="ascii").splitlines()
                first = rows.index("VECTORS heat_flux double") + 1
                vectors = [tuple(map(float, row.split())) for row in rows[first:]]
                if alteration == "swap":
                    far = max(range(len(vectors)), key=lambda i: math.dist(vectors[0], vectors[i]))
                    self.assertGreater(math.dist(vectors[0], vectors[far]), 1.)
                    rows[first], rows[first+far] = rows[first+far], rows[first]
                else:
                    rows[first] = " ".join(str(-x) for x in vectors[0])
                altered = self.directory / f"altered-{alteration}.vtk"
                altered.write_text("\n".join(rows) + "\n", encoding="ascii")

                class AlteredFluxProcess(QProcess):
                    def setProgram(self, _program):
                        super().setProgram(sys.executable)

                    def setArguments(self, arguments):
                        super().setArguments([
                            "-c", "import shutil,sys; shutil.copyfile(sys.argv[1],sys.argv[2]); "
                            "sys.stdout.buffer.write(" + repr(summary) + ")",
                            str(altered), arguments[-1],
                        ])

                with patch("toxal_desktop.app.QProcess", AlteredFluxProcess):
                    self.assertFalse(self.wait_for_study(self.win.start_solve))
                self.assertIn("Fourier heat flux", self.win.console.toPlainText())
                self.assertEqual(self.win.vtk, accepted)
                self.assertEqual(self.win.study_output, summary)
                self.assertTrue(self.win.flux_export_action.isEnabled())

    def test_nonexistent_fixed_boundary_cannot_report_heat_flow(self):
        # A Robin film anchors the box, but none of its nodes is prescribed.
        self.win.editor.set_boundary("xmin", "convection", "4", "310")
        self.win.editor.set_boundary("xmax", "convection", "5", "295")
        self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
        original, previous = self.win.study_output, self.win.vtk
        fixture = self.directory / "robin-only.vtk"
        fixture.write_bytes(previous.read_bytes())
        records = dict(line.split() for line in original.decode("ascii").splitlines()[1:])
        self.assertEqual(float(records["fixed_out_W"]), 0.0)

        for nonexistent in ("0.5", "-0.5"):
            with self.subTest(fixed_out_W=nonexistent):
                # Adjust the reported defect by the opposite amount so the
                # signed identity still passes and all VTK data is unchanged.
                decoy = records | {
                    "fixed_out_W": nonexistent,
                    "balance_defect_W": repr(float(records["balance_defect_W"]) - float(nonexistent)),
                }
                payload = ("TOXAL_RESULT 1\n" + "".join(
                    f"{key} {value}\n" for key, value in decoy.items())).encode("ascii")

                class WrongFixedPowerProcess(QProcess):
                    def setProgram(self, _program):
                        super().setProgram(sys.executable)

                    def setArguments(self, arguments):
                        super().setArguments([
                            "-c", "import shutil, sys; shutil.copyfile(sys.argv[1], sys.argv[2]); "
                            "sys.stdout.buffer.write(" + repr(payload) + ")",
                            str(fixture), arguments[-1],
                        ])

                before = self.win.vtk
                with patch("toxal_desktop.app.QProcess", WrongFixedPowerProcess):
                    self.assertFalse(self.wait_for_study(self.win.start_solve))
                self.assertIn("no prescribed-temperature boundary", self.win.statusBar().currentMessage())
                self.assertEqual(self.win.vtk, before)
                self.assertEqual(self.win.study_output, original)
                self.assertTrue(self.win.export_action.isEnabled())

        # A real Dirichlet face is allowed to exchange heat.
        self.win.editor.set_boundary("xmin", "temperature", "350")
        self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
        records = dict(line.split() for line in self.win.study_output.decode("ascii").splitlines()[1:])
        self.assertLess(float(records["fixed_out_W"]), 0.0)

    def test_convective_face_uses_native_diagonal_and_signed_cancellation(self):
        from toxal_desktop.app import _verify_box_convection_power

        # x=0 has 330 K on its diagonal and 300 K off the diagonal. Two
        # linear triangles integrate to 320 K, not the four-node mean 315 K.
        # y-z face area = 6 m², so h=2 and ambient=300 give +240 W.
        field = NodalField([[0., 1.], [0., 2.], [0., 3.]],
                           array("d", [330, 300, 300, 300, 300, 300, 330, 300]))
        outgoing = ("xmin", "2", "300")
        incoming = ("xmax", "2", "320")
        _verify_box_convection_power(240., field, (outgoing,))
        _verify_box_convection_power(0., field, (outgoing, incoming))
        with self.assertRaisesRegex(ValueError, "convective power"):
            _verify_box_convection_power(180., field, (outgoing,))
        with self.assertRaisesRegex(ValueError, "convective power"):
            _verify_box_convection_power(1., field, (outgoing, incoming))

    def test_box_summary_distinguishes_fixed_nodes_from_solved_unknowns(self):
        fields = self.win.editor.fields
        for name, value in (("ny", "3"), ("nz", "2"), ("k", "2")):
            fields[name].setText(value)
        self.win.editor.set_boundary("xmin", "temperature", "400")
        self.win.editor.set_boundary("xmax", "temperature", "300")
        for nx, count in ((1, 0), (2, 12)):
            with self.subTest(nx=nx):
                fields["nx"].setText(str(nx))
                self.assertTrue(self.wait_for_study(self.win.start_solve))
                field = self.win.view.canvas.field
                for x in range(nx + 1):
                    self.assertAlmostEqual(field.value((x, 1, 1)), 400 - 100 * x / nx, places=9)
                self.win.copy_summary_action.trigger()
                records = dict(line.split() for line in
                               self.win.study_output.decode("ascii").splitlines()[1:])
                for report in (self.win.summary.text(), QApplication.clipboard().text()):
                    self.assertIn(f"{count} free temperature unknowns", report)
                    if count:
                        self.assertIn("Maximum reassembled free-node residual "
                                      + repr(float(records["max_free_residual_W"])) + " W", report)
                    else:
                        self.assertIn("All mesh temperatures are prescribed; no free equations were solved.", report)
                        self.assertNotIn("Warning: CG stopped before iterating", report)

    def test_fully_prescribed_box_rejects_impossible_free_equation_report(self):
        self.win.editor.fields["nx"].setText("1")
        self.win.editor.fields["absolute"].setText("1e-8")
        self.win.editor.set_boundary("xmin", "temperature", "400")
        self.win.editor.set_boundary("xmax", "temperature", "300")
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        original, accepted = self.win.study_output, self.win.vtk
        fixture = self.directory / "fully-prescribed.vtk"
        fixture.write_bytes(accepted.read_bytes())
        records = dict(line.split() for line in original.decode("ascii").splitlines()[1:])
        for mutation in ({"max_free_residual_W": "1e-9"},
                         {"initial_residual": "1e-9", "residual": "1e-9"}):
            with self.subTest(mutation=mutation):
                modified = records | mutation
                payload = ("TOXAL_RESULT 1\n" + "".join(f"{k} {v}\n" for k, v in modified.items())).encode("ascii")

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
                    self.assertFalse(self.wait_for_study(self.win.start_solve))
                self.assertIn("no free temperature unknowns", self.win.statusBar().currentMessage())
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
        accepted_summary = self.win.summary.text()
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
                self.assertEqual(self.win.summary.text(), accepted_summary)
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

    def test_box_rejects_incomplete_or_inconsistent_vtk_cell_fields(self):
        self.win.editor.fields["source"].setText("2.25")
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        original_path = self.win.vtk
        original = original_path.read_bytes()
        summary = self.win.study_output
        records = original.decode("ascii").splitlines()
        material = records.index("SCALARS material_id int 1") + 2
        generation = records.index("SCALARS heat_generation double 1") + 2
        flux = records.index("VECTORS heat_flux double") + 1
        fixture = self.directory / "cell-result.vtk"

        class FixtureProcess(QProcess):
            def setProgram(self, _program):
                super().setProgram(sys.executable)

            def setArguments(self, arguments):
                super().setArguments([
                    "-c", "import shutil, sys; shutil.copyfile(sys.argv[1], sys.argv[2]); "
                    "sys.stdout.buffer.write(" + repr(summary) + ")",
                    str(fixture), arguments[-1],
                ])

        cell = next(i + 1 for i, row in enumerate(records) if row.startswith("CELLS "))
        invert = records.copy()
        n, a, b, c, d = records[cell].split()
        invert[cell] = f"{n} {b} {a} {c} {d}"
        mutations = (
            ("missing cell section", records[:material - 3], "Truncated"),
            ("wrong material tag", records[:material] + ["2"] + records[material + 1:], "material"),
            ("wrong heat generation", records[:generation] + ["0"] + records[generation + 1:], "heat generation"),
            ("nonfinite flux", records[:flux] + ["nan 0 0"] + records[flux + 1:], "heat flux"),
            ("missing flux component", records[:flux] + ["0 0"] + records[flux + 1:], "heat flux"),
            ("truncated cell data", records[:-1], "Truncated"),
            ("unexpected trailing data", records + ["extra"], "trailing"),
            ("inverted tetrahedron", invert, "Inverted tetrahedron"),
        )
        for label, lines, diagnostic in mutations:
            with self.subTest(label=label):
                fixture.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
                with patch("toxal_desktop.app.QProcess", FixtureProcess):
                    self.assertFalse(self.wait_for_study(self.win.start_solve))
                self.assertIn(diagnostic, self.win.console.toPlainText())
                self.assertEqual(self.win.vtk, original_path)
                self.assertEqual(self.win.study_output, summary)
                self.assertTrue(self.win.bundle_action.isEnabled())

        fixture.write_bytes(original)
        with patch("toxal_desktop.app.QProcess", FixtureProcess):
            self.assertTrue(self.wait_for_study(self.win.start_solve))
        path = self.directory / "validated.vtk"
        self.assertTrue(self.win.export_to(path))
        self.assertEqual(path.read_bytes(), original)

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

    def test_external_edit_during_native_save_preserves_both_versions(self):
        current = self.directory / "current.toxal"
        editor = self.win.editor
        editor.fields["project"].setText("original-wall")
        self.assertTrue(self.win.save_to(current))
        external = current.read_bytes().replace(b"original-wall", b"external-wall")
        self.assertTrue(self.win.open_path(current))
        editor.fields["project"].setText("local-wall")
        invoke = self.win._invoke

        def edit_during_save(*args):
            self.assertEqual(args[0], "save-as")
            current.write_bytes(external)
            return invoke(*args)

        with patch.object(self.win, "_invoke", side_effect=edit_during_save):
            self.click_action(self.win.save_action)
        self.assertEqual(current.read_bytes(), external)
        self.assertEqual(self.win.path, current)
        self.assertTrue(self.win.dirty)
        self.assertEqual(editor.fields["project"].text(), "local-wall")
        self.assertIn("changed while saving", self.win.statusBar().currentMessage())
        self.assertIn("Save as", self.win.statusBar().currentMessage())

    def test_file_created_during_save_as_is_not_replaced(self):
        current = self.directory / "current.toxal"
        target = self.directory / "copy.toxal"
        editor = self.win.editor
        self.assertTrue(self.win.save_to(current))
        original = current.read_bytes()
        editor.fields["project"].setText("local-wall")
        external = original.replace(b"untitled", b"elsewhere")
        self.assertNotEqual(external, original)
        invoke = self.win._invoke

        def create_during_save(*args):
            self.assertEqual(args[0], "save-as")
            target.write_bytes(external)
            return invoke(*args)

        with (patch.object(QFileDialog, "getSaveFileName", return_value=(str(target), "")),
              patch.object(self.win, "_invoke", side_effect=create_during_save)):
            self.assertFalse(self.win.save_as())
        self.assertEqual(target.read_bytes(), external)
        self.assertEqual(current.read_bytes(), original)
        self.assertEqual(self.win.path, current)
        self.assertTrue(self.win.dirty)
        self.assertIn("changed while saving", self.win.statusBar().currentMessage())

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

    def test_box_physical_field_errors_focus_and_do_not_launch_runner(self):
        editor = self.win.editor
        destination = self.directory / "geometry.toxal"
        self.assertTrue(self.win.save_to(destination))
        original = destination.read_bytes()
        for key, invalid, corrected, page, diagnostic in (
            ("lx", "0", "0.5", "Geometry", "Length X"),
            ("ly", "1e999", "0.5", "Geometry", "Length Y"),
            ("lz", "0_5", "0.5", "Geometry", "Length Z"),
            ("nx", "2.5", "8", "Mesh", "X subdivisions"),
            ("ny", "-3", "3", "Mesh", "Y subdivisions"),
            ("nz", "2048", "2", "Mesh", "196608 tetrahedra"),
            ("k", "-1", "2", "Material", "Isotropic conductivity"),
        ):
            with self.subTest(field=key, invalid=invalid):
                widget = editor.fields[key]
                widget.setText(invalid)
                try:
                    editor.tree.setCurrentItem(editor.tree.topLevelItem(0))
                    with patch.object(self.win, "_invoke", wraps=self.win._invoke) as invoke:
                        self.assertFalse(self.win.save_to(destination))
                        invoke.assert_not_called()
                    self.assertEqual(destination.read_bytes(), original)
                    self.assertTrue(self.win.dirty)
                    self.assertEqual(editor.tree.currentItem().text(0), page)
                    self.assertEqual(widget.selectedText(), invalid)
                    self.assertIn(diagnostic, self.win.statusBar().currentMessage())
                    with patch.object(self.win, "_start_job", wraps=self.win._start_job) as launch:
                        self.win.start_solve()
                        launch.assert_not_called()
                    self.assertIsNone(self.win.job)
                    self.assertTrue(widget.hasFocus())
                finally:
                    widget.setText(corrected)
        self.assertTrue(self.wait_for_study(self.win.start_solve))

    def test_overlong_box_paste_never_saves_or_solves_a_truncated_number(self):
        w, editor = self.win, self.win.editor
        path = self.directory / "original.toxal"
        self.assertTrue(w.save_to(path))
        original = path.read_bytes()
        clipboard = self.app.clipboard()
        clipboard_before = clipboard.text()
        self.addCleanup(clipboard.setText, clipboard_before)
        controls = (
            (editor.fields["lx"], "0.5" + "0" * 97 + "e-1", "0.05", "Geometry", "Length X"),
            (editor.fields["nz"], "0" * 99 + "1" + "2", "12", "Mesh", "Z subdivisions"),
            (editor.sides["xmax"][2], "300." + "0" * 96 + "e-1", "30", "Boundaries", "ambient temperature"),
        )
        for field, candidate, concise, page, diagnostic in controls:
            with self.subTest(page=page):
                previous = field.text()
                tab = editor.token_locations[field][0]
                editor.tree.setCurrentItem(tab)
                field.setFocus()
                field.selectAll()
                clipboard.setText(candidate)
                field.paste()
                with patch.object(w, "_invoke", wraps=w._invoke) as invoke:
                    self.assertFalse(w.save_to(path), "Accepted a truncated physical value")
                    invoke.assert_not_called()
                self.assertEqual(path.read_bytes(), original)
                self.assertEqual(editor.tree.currentItem().text(0), page)
                self.assertIn(diagnostic, w.statusBar().currentMessage())
                self.assertIn("100 characters", w.statusBar().currentMessage())
                self.assertEqual(field.selectedText(), candidate)
                with patch.object(w, "_start_job", wraps=w._start_job) as launch:
                    w.start_solve()
                    launch.assert_not_called()
                self.assertIn("100 characters", w.statusBar().currentMessage())
                field.setText(concise)
                self.assertTrue(self.wait_for_study(w.start_solve))
                self.assertTrue(w.export_action.isEnabled())
                field.setText(previous)
        self.assertEqual(path.read_bytes(), original)
        editor.fields["lx"].setText("0.5" + "0" * 97)
        self.assertTrue(w.save_to(path))
        self.assertEqual(path.read_bytes(), original)

    def test_box_identifiers_localize_native_rejections(self):
        w, editor = self.win, self.win.editor
        path = self.directory / "preflight.toxal"
        self.assertTrue(w.save_to(path))
        original = path.read_bytes()
        for key, invalid, page, diagnostic in (
            ("project", "1demo", "Project", "start with a letter"),
            ("geometry", "box.draft", "Geometry", "letters, digits, underscores or hyphens"),
            ("material", "M"*65, "Material", "64 characters"),
            ("study", "mesh", "Study", "already used as Mesh ID"),
        ):
            with self.subTest(field=key, input_length=len(invalid)):
                field = editor.fields[key]
                initial = field.text()
                field.setText(invalid)
                try:
                    with patch.object(w, "_invoke", wraps=w._invoke) as invoke:
                        self.assertFalse(w.save_to(path))
                        invoke.assert_not_called()
                    self.assertEqual(path.read_bytes(), original)
                    self.assertTrue(field.hasFocus())
                    self.assertEqual(editor.tree.currentItem().text(0), page)
                    self.assertEqual(field.selectedText(), invalid)
                    self.assertIn(diagnostic, w.statusBar().currentMessage())
                    with patch.object(w, "_start_job", wraps=w._start_job) as job:
                        w.start_solve()
                        job.assert_not_called()
                finally:
                    field.setText(initial)
        # Native IDs are case-sensitive and accept exactly 64 characters.
        editor.fields["mesh"].setText("Mesh")
        editor.fields["study"].setText("mesh")
        editor.fields["project"].setText("A" + "p"*60 + "-_0")
        self.assertTrue(w.save_to(path), w.statusBar().currentMessage())
        self.assertIn(b"structured_tet 8 3 2", path.read_bytes())
        self.assertTrue(self.wait_for_study(w.start_solve), w.console.toPlainText())
        self.assertIn(b"nodes 108", w.study_output)

    def test_box_solver_settings_refuse_invalid_values_before_native_launch(self):
        editor = self.win.editor
        destination = self.directory / "solver-settings.toxal"
        self.assertTrue(self.win.save_to(destination))
        original = destination.read_bytes()
        controls = {"iterations": "2000", "relative": "1e-13", "absolute": "1e-14", "source": "0"}
        for overrides, target, diagnostic in (
            ({"iterations": "0"}, "iterations", "between 1 and 100000"),
            ({"iterations": "100001"}, "iterations", "between 1 and 100000"),
            ({"iterations": "9.5"}, "iterations", "whole number"),
            ({"iterations": "9"*4500}, "iterations", "at most 100 characters"),
            ({"relative": "1"}, "relative", "less than 1"),
            ({"relative": "-1e-3"}, "relative", "nonnegative"),
            ({"absolute": "-1e-3"}, "absolute", "nonnegative"),
            ({"absolute": "1e-999"}, "absolute", "too small"),
            ({"absolute": "0", "relative": "0"}, "absolute", "at least one"),
            ({"source": "1e999"}, "source", "finite"),
        ):
            with self.subTest(field=target, example=overrides[target][:15]):
                for key, val in (controls | overrides).items():
                    editor.fields[key].setText(val)
                editor.tree.setCurrentItem(editor.tree.topLevelItem(0))
                with patch.object(self.win, "_invoke", wraps=self.win._invoke) as invoke:
                    self.assertFalse(self.win.save_to(destination))
                    invoke.assert_not_called()
                self.assertEqual(destination.read_bytes(), original)
                self.assertTrue(editor.fields[target].hasFocus())
                self.assertEqual(editor.tree.currentItem().text(0), "Study")
                self.assertIn(diagnostic, self.win.statusBar().currentMessage())
                with patch.object(self.win, "_start_job", wraps=self.win._start_job) as start:
                    self.win.start_solve()
                    start.assert_not_called()
                self.assertIsNone(self.win.job)

    def test_box_solver_settings_match_native_at_valid_limits(self):
        editor = self.win.editor
        editor.set_boundary("xmin", "temperature", "300")
        # Exact equilibrium also makes a one-iteration budget a valid solve.
        for i, (budget, relative, absolute) in enumerate((
                ("000001", "0", "1e-14"), ("100000", "1e-13", "-0.0"),
                ("00100000", "0.9999999999999999", "0"),
        )):
            with self.subTest(budget=budget, relative=relative):
                for key, v in zip(("iterations", "relative", "absolute"), (budget, relative, absolute), strict=True):
                    editor.fields[key].setText(v)
                editor.fields["source"].setText("-0.0")
                user_text = editor.text()
                solver_line = next(line for line in user_text.splitlines() if line.startswith("solver "))
                self.assertEqual(solver_line.split()[-3:], [budget, relative, absolute])
                project = self.directory / f"valid-{i}.toxal"
                self.assertTrue(self.win.save_to(project), self.win.console.toPlainText())
                native_show = subprocess.run([RUNNER, "show", str(project)], text=True, capture_output=True)
                self.assertEqual(native_show.returncode, 0, native_show.stderr)
                self.assertTrue(self.wait_for_study(self.win.start_solve), self.win.console.toPlainText())
                self.assertEqual(self.win.view.canvas.field.volume_average_kelvin, 300.0)

    def test_box_boundary_errors_point_to_actual_conflicting_face_before_launch(self):
        editor = self.win.editor
        destination = self.directory / "boundary-model.toxal"
        self.assertTrue(self.win.save_to(destination))
        original = destination.read_bytes()
        cases = (
            ("ymin", "temperature", "350", "", 1, ("xmin", "share an edge")),
            ("xmax", "convection", "0", "300", 1, ("greater than zero",)),
            ("xmax", "convection", "12", "-1", 2, ("nonnegative",)),
            ("zmax", "outward_flux", "1e999", "", 1, ("finite",)),
            ("xmin", "temperature", "-1e-999", "", 1, ("too small to represent",)),
        )
        for side, kind, value, ambient, index, fragments in cases:
            with self.subTest(side=side, value=value, ambient=ambient):
                editor.reset_model()
                editor.set_boundary(side, kind, value, ambient)
                widget = editor.sides[side][index]
                editor.tree.setCurrentItem(editor.tree.topLevelItem(0))
                with patch.object(self.win, "_invoke", wraps=self.win._invoke) as invoke:
                    self.assertFalse(self.win.save_to(destination))
                    invoke.assert_not_called()
                self.assertEqual(destination.read_bytes(), original)
                self.assertEqual(editor.tree.currentItem().text(0), "Boundaries")
                self.assertTrue(widget.hasFocus())
                self.assertEqual(widget.selectedText(), widget.text())
                with patch.object(self.win, "_start_job", wraps=self.win._start_job) as launch:
                    self.win.start_solve()
                    launch.assert_not_called()
                for fragment in fragments:
                    self.assertIn(fragment, self.win.statusBar().currentMessage())

    def test_box_unanchored_preflight_requires_a_temperature_reference(self):
        editor = self.win.editor
        editor.set_boundary("xmin", "insulated")
        editor.set_boundary("xmax", "outward_flux", "-1.5")
        editor.tree.setCurrentItem(editor.tree.topLevelItem(0))
        with patch.object(self.win, "_start_job", wraps=self.win._start_job) as launch:
            self.win.start_solve()
            launch.assert_not_called()
        self.assertEqual(editor.tree.currentItem().text(0), "Boundaries")
        self.assertTrue(editor.sides["xmin"][0].hasFocus())
        self.assertIn("Add a fixed temperature or convection", self.win.statusBar().currentMessage())
        editor.set_boundary("xmin", "convection", "5", "300")
        self.assertTrue(self.wait_for_study(self.win.start_solve))

    def test_box_adjacent_matching_temperatures_allow_distinct_numeric_spelling(self):
        editor = self.win.editor
        editor.set_boundary("xmin", "temperature", "0e0")
        editor.set_boundary("ymin", "temperature", "-0.0")
        edit = editor.text(focus_error=True)
        self.assertIn("xmin temperature 0e0", edit)
        self.assertIn("ymin temperature -0.0", edit)
        self.assertTrue(self.win.save_to(self.directory / "matching.toxal"))
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        editor.set_boundary("ymin", "insulated")
        editor.set_boundary("xmax", "temperature", "400")
        self.assertTrue(self.wait_for_study(self.win.start_solve))

    def test_box_mesh_preview_matches_solver_and_updates_for_pending_edits(self):
        w, e = self.win, self.win.editor
        self.assertFalse(w.dirty)
        self.assertIn("108 nodes", e.mesh_preview.text())
        self.assertIn("288 tetrahedra", e.mesh_preview.text())
        self.assertIn("96 free temperatures", e.mesh_preview.text())
        e.fields["nx"].setText("1")
        e.set_boundary("xmax", "temperature", "300")
        self.assertIn("0 free temperatures", e.mesh_preview.text())
        self.assertTrue(self.wait_for_study(w.start_solve))
        self.assertIn("24 nodes", w.summary.text())
        self.assertIn("36 tetrahedra", w.summary.text())
        self.assertIn("0 free temperature unknowns", w.summary.text())
        self.assertIn("24 nodes", e.mesh_preview.text())
        self.assertIn("36 tetrahedra", e.mesh_preview.text())

        for value in ("", "2.5", "0", "0" * 100 + "1", "٣"):
            with self.subTest(value=value):
                e.fields["nz"].setText(value)
                self.assertIn("positive whole numbers", e.mesh_preview.text())
                self.assertNotIn("nodes", e.mesh_preview.text())
        for field, value in (("nx", "0032"), ("ny", "32"), ("nz", "32")):
            e.fields[field].setText(value)
        self.assertIn("196,608 tetrahedra", e.mesh_preview.text())
        self.assertNotIn("Over limit", e.mesh_preview.text())
        e.fields["nz"].setText("33")
        self.assertIn("202,752 tetrahedra", e.mesh_preview.text())
        self.assertIn("Over limit: 196,608 tetrahedra maximum", e.mesh_preview.text())
        e.fields["nz"].setText("9" * 100)
        self.assertIn("More than 999,999,999 tetrahedra", e.mesh_preview.text())
        with patch.object(w, "_start_job", wraps=w._start_job) as launch:
            w.start_solve()
            launch.assert_not_called()
        w.dirty = False
        w.new_project()
        self.assertFalse(w.dirty)
        self.assertIn("288 tetrahedra", e.mesh_preview.text())

    def test_box_preflight_matches_native_at_grid_limit_and_preserves_lexemes(self):
        fields = self.win.editor.fields
        for key, value in {"nx": "0032", "ny": "32", "nz": "32", "lx": ".5",
                           "ly": "5.E-1", "lz": "5e+0", "k": "2e-1"}.items():
            fields[key].setText(value)
        project = self.win.editor.text(focus_error=True)
        self.assertIn("structured_tet 0032 32 32", project)
        self.assertIn("box .5 5.E-1 5e+0", project)
        path = self.directory / "limit.toxal"
        self.assertTrue(self.win.save_to(path))
        fields["nz"].setText("33")
        with self.assertRaisesRegex(ValueError, "196608 tetrahedra"):
            self.win.editor.text(focus_error=True)
        path.write_text(project.replace("0032 32 32", "0032 32 33"), encoding="ascii")
        rejected = subprocess.run([RUNNER, "show", str(path)], capture_output=True, check=False)
        self.assertNotEqual(rejected.returncode, 0)
        self.assertIn(b"project cell limit", rejected.stderr)
        for key, value in {"nx": "32768", "ny": "1", "nz": "1"}.items():
            fields[key].setText(value)
        self.assertTrue(self.win.save_to(self.directory / "asymmetric-grid.toxal"))

    def test_invalid_save_solve_and_open_preserve_project(self):
        path = self.directory / "saved.toxal"
        self.assertTrue(self.win.save_to(path))
        expected = path.read_bytes()
        self.win.editor.fields["k"].setText("-1")
        self.assertFalse(self.win.save_to(path))
        self.assertEqual(expected, path.read_bytes())
        self.win.start_solve()
        self.assertIsNone(self.win.job)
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

    def test_open_scalar_box_does_not_reuse_previous_projects_tensor(self):
        editor = self.win.editor
        examples = Path(__file__).resolve().parents[2] / "examples" / "projects"
        scalar = self.directory / "scalar.toxal"
        scalar.write_text((examples / "convecting_wall.toxal").read_text().replace(
            "isotropic 2", "isotropic 7"), encoding="ascii")
        tensor = self.directory / "tensor.toxal"
        shutil.copyfile(examples / "anisotropic_wall.toxal", tensor)
        self.assertTrue(self.win.open_path(tensor))
        self.assertTrue(self.win.open_path(scalar))
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        scalar_field = tuple(self.win.view.canvas.field.values)

        editor.material_mode.setCurrentIndex(editor.material_mode.findData("anisotropic"))
        keys = ("kxx", "kyy", "kzz", "kxy", "kxz", "kyz")
        self.assertEqual([float(editor.fields[key].text()) for key in keys], [7, 7, 7, 0, 0, 0])
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        tensor_field = self.win.view.canvas.field.values
        self.assertEqual(len(tensor_field), len(scalar_field))
        self.assertLess(max(abs(a - b) for a, b in zip(scalar_field, tensor_field)), 1e-9)
        self.assertEqual(scalar.read_text().count("isotropic 7"), 1)

    def test_open_tensor_box_requires_a_new_scalar_instead_of_reusing_old_value(self):
        editor = self.win.editor
        examples = Path(__file__).resolve().parents[2] / "examples" / "projects"
        tensor = self.directory / "tensor.toxal"
        original = (examples / "anisotropic_wall.toxal").read_bytes()
        tensor.write_bytes(original)
        editor.fields["k"].setText("99")
        self.assertTrue(self.win.open_path(tensor))
        editor.material_mode.setCurrentIndex(editor.material_mode.findData("isotropic"))
        self.assertEqual(editor.fields["k"].text(), "")
        output = self.directory / "must-not-exist.toxal"
        self.assertFalse(self.win.save_to(output))
        self.assertFalse(output.exists())
        self.assertEqual(tensor.read_bytes(), original)
        editor.fields["k"].setText("9")
        self.assertTrue(self.win.save_to(output))
        self.assertIn("isotropic 9", output.read_text())
        editor.material_mode.setCurrentIndex(editor.material_mode.findData("anisotropic"))
        self.assertIn("anisotropic 2 3 4", editor.text())

    def test_tensor_preflight_localizes_invalid_inputs_before_save_or_solve(self):
        editor = self.win.editor
        destination = self.directory / "material.toxal"
        self.assertTrue(self.win.save_to(destination))
        before = destination.read_bytes()
        tensor_keys = ("kxx", "kyy", "kzz", "kxy", "kxz", "kyz")
        cases = (
            ({"kxx": "0"}, "kxx", "greater than zero"),
            ({"kyy": "1e999"}, "kyy", "greater than zero"),
            ({"kxy": "NaN"}, "kxy", "finite number"),
            ({"kxz": "-1e-999"}, "kxz", "too small to represent"),
            ({"kxy": "-1"}, "kxy", "between Kxx and Kyy"),
            ({"kxy": "0.9", "kxz": "0.9", "kyz": "-0.9"}, None, "positive definite"),
        )
        mode = editor.material_mode
        mode.setCurrentIndex(mode.findData("anisotropic"))
        for changes, focus, diagnostic in cases:
            with self.subTest(changes=changes):
                for key, value in zip(tensor_keys, ("1", "1", "1", "0", "0", "0")):
                    editor.fields[key].setText(changes.get(key, value))
                editor.tree.setCurrentItem(editor.tree.topLevelItem(0))
                with patch.object(self.win, "_invoke", wraps=self.win._invoke) as invoke:
                    self.assertFalse(self.win.save_to(destination))
                    invoke.assert_not_called()
                self.assertEqual(destination.read_bytes(), before)
                self.assertEqual(editor.tree.currentItem().text(0), "Material")
                widget = editor.fields[focus] if focus else mode
                self.assertTrue(widget.hasFocus())
                if focus:
                    self.assertEqual(widget.selectedText(), changes[focus])
                self.assertIn(diagnostic, self.win.statusBar().currentMessage())
                with patch.object(self.win, "_start_job", wraps=self.win._start_job) as launch:
                    self.win.start_solve()
                    launch.assert_not_called()
                self.assertIsNone(self.win.job)
                self.assertTrue(widget.hasFocus())
        for key, value in zip(tensor_keys, ("2", "3", "4", "0.25", "-.15", "-0e99")):
            editor.fields[key].setText(value)
        self.assertIn("anisotropic 2 3 4 0.25 -.15 -0e99", editor.text())
        self.assertTrue(self.win.save_to(destination))
        self.assertTrue(self.wait_for_study(self.win.start_solve))

    def test_tensor_preflight_leaves_native_numeric_pivot_floor_authoritative(self):
        editor = self.win.editor
        mode = editor.material_mode
        mode.setCurrentIndex(mode.findData("anisotropic"))
        tensor = ("kxx", "kyy", "kzz", "kxy", "kxz", "kyz")
        path = self.directory / "tensor-check.toxal"
        for values, expected in (
            (("1e-200", "1e200", "1", "-.25", "0e-900", "-0.0"), True),
            (("1", "1", "1", "0.9999999999999999", "0", "0"), False),
        ):
            with self.subTest(values=values):
                for key, value in zip(tensor, values):
                    editor.fields[key].setText(value)
                candidate = editor.text(focus_error=True)
                self.assertIn("anisotropic " + " ".join(values), candidate)
                path.write_text(candidate, encoding="ascii")
                result = subprocess.run([RUNNER, "show", str(path)], capture_output=True, check=False)
                self.assertEqual(result.returncode == 0, expected, result.stderr)
                if not expected:
                    self.assertIn(b"second pivot", result.stderr)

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

    def test_box_vtk_accepts_only_positive_tetrahedral_orientation(self):
        for axis in "xyz":
            self.win.editor.fields[f"n{axis}"].setText("1")
        self.assertTrue(self.wait_for_study(self.win.start_solve))
        records = self.win.vtk.read_text(encoding="ascii").splitlines()
        points = records.index("POINTS 8 double") + 1
        coords = [tuple(map(float, row.split())) for row in records[points:points+8]]
        cell_start = records.index("CELLS 6 30") + 1
        candidate = self.directory / "orientation.vtk"

        def signed_six_volume(nodes):
            a, b, c, d = (coords[n] for n in nodes)
            u, v, w = ([p[i] - a[i] for i in range(3)] for p in (b, c, d))
            return sum(u[i] * (v[(i+1)%3]*w[(i+2)%3] - v[(i+2)%3]*w[(i+1)%3])
                       for i in range(3))

        for cell in range(6):
            row = cell_start + cell
            original = tuple(map(int, records[row].split()[1:]))
            original_volume = signed_six_volume(original)
            self.assertGreater(original_volume, 0.)
            for nodes in permutations(original):
                volume = signed_six_volume(nodes)
                self.assertEqual(abs(volume), original_volume)
                changed = records.copy()
                changed[row] = "4 " + " ".join(map(str, nodes))
                candidate.write_text("\n".join(changed) + "\n", encoding="ascii")
                with self.subTest(cell=cell, nodes=nodes):
                    if volume < 0:
                        with self.assertRaisesRegex(ValueError, "Inverted tetrahedron"):
                            NodalField.read(candidate, (1, 1, 1))
                    else:
                        parsed = NodalField.read(candidate, (1, 1, 1))
                        self.assertEqual(parsed.values, self.win.view.canvas.field.values)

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


class DesktopFixtureLifecycle(unittest.TestCase):
    def test_teardown_destroys_closed_test_window_before_next_fixture(self):
        # Retain the wrapper intentionally: closing it must not defer C++
        # destruction until whichever later Qt callback triggers Python GC.
        DesktopWorkflow.setUpClass()
        for iteration in range(3):
            with self.subTest(iteration=iteration):
                fixture = DesktopWorkflow()
                fixture.setUp()
                window = fixture.win
                destroyed = []
                window.destroyed.connect(lambda: destroyed.append(True))
                fixture.tearDown()
                self.assertTrue(fixture.doCleanups())
                self.assertEqual(destroyed, [True])


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python test_desktop.py INSTALLED_SOLVER_BIN_DIR")
    name = "toxal-run.exe" if os.name == "nt" else "toxal-run"
    RUNNER = str((Path(sys.argv.pop(1)) / name).resolve(strict=True))
    unittest.main(verbosity=2)
