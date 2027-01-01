"""Actual Linux Qt imported-mesh child-process protocol and ownership tests."""
import os
from pathlib import Path
import sys
import tempfile
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6.QtCore import QCoreApplication, QEvent, QEventLoop, QProcess, QTimer
from PySide6.QtWidgets import QApplication
from toxal_desktop.mesh_study import MeshStudyDialog
from toxal_desktop.process_capture import DIAGNOSTIC_LIMIT, SOLVE_STDOUT_LIMIT

RUNNER = None


@unittest.skipUnless(os.name == "posix", "POSIX executable-script controls")
class ImportedProcessCaptureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])
        cls.fixture = (Path(__file__).resolve().parents[2] /
                       "examples/gmsh_diffusion_3d/two_layer_wall.msh")

    def setUp(self):
        self.work = tempfile.TemporaryDirectory(prefix="toxal-capture-test-")
        self.addCleanup(self.work.cleanup)
        self.directory = Path(self.work.name)
        source = self.directory / "reference wall.msh"
        source.write_bytes(self.fixture.read_bytes())
        self.dialog = MeshStudyDialog(None, RUNNER, source, lambda *_a, **_kw: None)
        self.addCleanup(self.close_dialog)
        for field, value in zip(self.dialog.inputs, ("2", "101", "400", "102", "300")):
            field.setText(value)
        self.dialog.show()

    def close_dialog(self):
        d = self.dialog
        if d.job is not None:
            self.run_until_finished(d.cancel)
        d.close()
        d.deleteLater()
        QCoreApplication.sendPostedEvents(d, QEvent.Type.DeferredDelete)

    def wrapper(self, name, body):
        path = self.directory / name
        path.write_text(f"#!{sys.executable}\nimport os,sys,time,subprocess\n"
                        f"NATIVE={RUNNER!r}\n" + body, encoding="utf-8")
        path.chmod(0o755)
        return str(path)

    def run_until_finished(self, start):
        d = self.dialog
        loop = QEventLoop()
        outcomes = []
        def done(ok):
            outcomes.append(ok)
            loop.quit()
        d.finished_study.connect(done)
        timer = QTimer()
        timer.setSingleShot(True)
        timer.timeout.connect(loop.quit)
        timer.start(5000)
        try:
            start()
            if not outcomes:
                loop.exec()
            self.assertEqual(len(outcomes), 1, "Imported process did not finish within watchdog")
            self.assertIsNone(d.job)
            self.assertIsNone(d.job_capture)
            return outcomes[0]
        finally:
            timer.stop()
            d.finished_study.disconnect(done)

    def assert_no_result(self):
        d = self.dialog
        self.assertIsNone(d.field)
        self.assertIsNone(d.summary)
        self.assertIsNone(d.accepted_output)
        for action in (d.export, d.bundle, d.node_csv, d.cell_csv,
                       d.probe, d.cell_probe):
            self.assertFalse(action.isEnabled())
        self.assertTrue(d.solve.isEnabled())

    def native_recovery(self):
        d = self.dialog
        d.runner = RUNNER
        self.assertTrue(self.run_until_finished(d.start), d.status.text())
        self.assertEqual(d.summary.nodes, 12)
        self.assertEqual(d.summary.tetrahedra, 12)
        for i in range(d.summary.nodes):
            point, temp = d.field.probe(i)
            self.assertAlmostEqual(temp, 400 - 100 * point[0], delta=1e-9)
        self.assertTrue(d.export.isEnabled())
        self.assertEqual(d.source.read_bytes(), self.fixture.read_bytes())
        return d.accepted_output, d.vtk.read_bytes()

    def test_stdout_and_stderr_early_limit_recovery(self):
        d = self.dialog
        original = self.native_recovery()
        for stream, fd, limit in (("stdout", 1, SOLVE_STDOUT_LIMIT),
                                  ("stderr", 2, DIAGNOSTIC_LIMIT)):
            with self.subTest(stream=stream):
                d.runner = self.wrapper(f"noisy-{stream}", (
                    f"for _ in range(256): os.write({fd},b'X'*4096)\n"
                    "time.sleep(30)\n"))
                self.assertFalse(self.run_until_finished(d.start))
                self.assertIn(f"{stream} exceeded the {limit}-byte output limit", d.status.text())
                self.assert_no_result()
                self.assertEqual(self.native_recovery(), original)

    def test_exact_diagnostic_limit_passes_one_extra_byte_fails(self):
        d = self.dialog
        original = self.native_recovery()
        for count, expected in ((DIAGNOSTIC_LIMIT, True), (DIAGNOSTIC_LIMIT + 1, False)):
            with self.subTest(count=count):
                d.runner = self.wrapper(f"stderr-{count}", (
                    "result=subprocess.run([NATIVE,*sys.argv[1:]],capture_output=True,check=True)\n"
                    "os.write(1,result.stdout)\n"
                    f"remaining={count}\n"
                    "while remaining:\n"
                    " n=os.write(2,b'X'*min(remaining,4096)); remaining-=n\n"))
                self.assertEqual(self.run_until_finished(d.start), expected, d.status.text())
                if expected:
                    self.assertEqual((d.accepted_output, d.vtk.read_bytes()), original)
                else:
                    self.assertIn("stderr exceeded", d.status.text())
                    self.assert_no_result()

    def test_failed_start_recovery_and_normal_exit_diagnostic(self):
        d = self.dialog
        d.runner = str(self.directory / "nonexistent")
        self.assertFalse(self.run_until_finished(d.start))
        self.assert_no_result()
        d.runner = self.wrapper("normal-error",
                                "os.write(2,b'expected solver diagnostic\\n');sys.exit(7)\n")
        self.assertFalse(self.run_until_finished(d.start))
        self.assertIn("expected solver diagnostic", d.status.text())
        self.assert_no_result()
        self.native_recovery()

    def test_cancellation_and_delayed_callbacks_do_not_touch_next_job(self):
        d = self.dialog
        old_jobs = []
        d.runner = self.wrapper("cancel-child", "time.sleep(30)\n")
        def start_cancel():
            d.start()
            old_jobs.append(d.job)
            d.cancel()
        self.assertFalse(self.run_until_finished(start_cancel))
        self.assertIn("cancelled", d.status.text().lower())
        self.assert_no_result()
        d.runner = self.wrapper("delay-native",
                                "time.sleep(.3); os.execv(NATIVE,[NATIVE,*sys.argv[1:]])\n")
        def start_delayed_signals():
            d.start()
            active = d.job
            old = old_jobs[0]
            d.capture_output(old, "stdout")
            d.capture_output(old, "stderr")
            d.complete(0, QProcess.ExitStatus.NormalExit, old)
            d.process_error(QProcess.ProcessError.FailedToStart, old)
            self.assertIs(d.job, active)
        self.assertTrue(self.run_until_finished(start_delayed_signals), d.status.text())
        self.assertTrue(d.export.isEnabled())
        self.assertEqual(d.summary.nodes, 12)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python test_imported_process_capture.py INSTALLED_SOLVER_BIN_DIR")
    RUNNER = str((Path(sys.argv.pop(1)) / "toxal-run").resolve(strict=True))
    unittest.main(verbosity=2)
