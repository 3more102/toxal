"""Exercise the imported tensor workflow with Qt and the installed solver."""
import hashlib
import json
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


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python test_imported_tensor_study.py INSTALLED_SOLVER_BIN_DIR")
    name = "toxal-run.exe" if os.name == "nt" else "toxal-run"
    harness.RUNNER = str((Path(sys.argv.pop(1)) / name).resolve(strict=True))
    unittest.main(verbosity=2, defaultTest="TensorStudy.test_tensor_conductivity_in_gui_and_version_three_replay")
