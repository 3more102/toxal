"""Capture an offscreen Qt solve using the existing desktop workflow fixture."""
import os
from pathlib import Path
import sys

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path("desktop/tests").resolve()))
import test_desktop as harness

harness.RUNNER = str(Path(sys.argv[1]).resolve(strict=True))
case = harness.DesktopWorkflow()
case.setUpClass()
case.setUp()
try:
    window = case.win
    window.resize(1440, 900)
    case.app.processEvents()
    case.assertTrue(case.wait_for_study(lambda: case.click_action(window.run_action)))
    case.assertIn("Convective power 75 W", window.summary.text())
    case.assertEqual(len(window.view.canvas.field.values), 108)
    window.view.plane.setCurrentIndex(2)
    case.app.processEvents()
    case.assertTrue(window.grab().save(sys.argv[2]))
finally:
    case.doCleanups()
