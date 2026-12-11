#!/usr/bin/env python3
"""Positive native round-trip and corrupt output controls for the portable audit."""

import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from run_thermal_m4_baseline import export_msh, read_vtk_temperature, structured_wall, wall_boundary_faces
from run_thermal_m4_transient import C, HORIZON, K, Q, STEPS, T0, WALL_NAMES
from verify_thermal_m4_result import CELL_HEADERS, FACE_HEADERS, LEDGER_HEADERS, NODE_HEADERS, expected_boundary, verify


def csv_file(path, header, data):
    with path.open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(data)


def native_packet(runner, folder, n):
    """Export a control from an actual local Toxal job, not a vendor result."""
    folder.mkdir()
    pts, cells = structured_wall(n)
    mesh = folder/"input.msh"
    vtk = folder/"native.vtk"
    ledger = folder/"native-ledger.csv"
    export_msh(mesh,pts,cells,n,boundary_names=WALL_NAMES)
    process = subprocess.run([str(runner.resolve()),str(mesh),
        "--material","wall",str(K),"--capacity","wall",str(C),"--initial",str(T0),
        "--dt",str(HORIZON/STEPS),"--steps",str(STEPS),"--scheme","cn",
        "--temperature","xminus",str(T0),"--temperature","xplus",str(T0),
        "--source",str(Q),"--vtk",str(vtk),"--energy-csv",str(ledger)],
        check=True, capture_output=True, text=True)
    (folder/"native.log").write_text(process.stdout,encoding="utf-8")
    pts, cells, temperatures = read_vtk_temperature(vtk,n)
    # Export local control with reordered IDs, vertex order and rows.
    # Face tags represent the geometric fixture used as native input.
    def node_id(index):
        return 100+7*(len(pts)-index)
    csv_file(folder/"nodes.csv",NODE_HEADERS,(
        (node_id(i),*pts[i],temperatures[i]) for i in reversed(range(len(pts)))))
    csv_file(folder/"tetrahedra.csv",CELL_HEADERS,(
        tuple(node_id(i) for i in reversed(cell)) for cell in reversed(cells)))
    faces = wall_boundary_faces(pts,cells,n)
    csv_file(folder/"boundary.csv",FACE_HEADERS,(
        (WALL_NAMES[tag],*(node_id(i) for i in reversed(face))) for face,tag in reversed(faces.items())))
    with ledger.open(newline="") as stream:
        records = [(r["step"],r["time_s"],r["heat_content_J"],r["source_energy_J"],
                    float(r["dirichlet_energy_J"])+float(r["neumann_energy_J"])+float(r["robin_energy_J"]))
                   for r in csv.DictReader(stream)]
    csv_file(folder/"ledger.csv",LEDGER_HEADERS,records)
    return verify(folder,n)


def controls(runner):
    class ResultControls(unittest.TestCase):
        @classmethod
        def setUpClass(cls):
            cls.directory = tempfile.TemporaryDirectory()
            cls.folder = Path(cls.directory.name)
            cls.clean = cls.folder/"clean"
            cls.science = native_packet(runner,cls.clean,4)

        @classmethod
        def tearDownClass(cls):
            cls.directory.cleanup()

        def altered(self, name, edit):
            folder = self.folder/self._testMethodName
            shutil.copytree(self.clean,folder)
            path = folder/name
            with path.open(newline="") as stream:
                data = list(csv.reader(stream))
            edit(data)
            csv_file(path,data[0],data[1:])
            return folder

        def test_accept_relabelled_and_reordered_native_results(self):
            self.assertTrue(self.science["result_packet_verified"])
            self.assertFalse(self.science["runtime_verified"])
            self.assertEqual(self.science["reference_free_nodes"],75)

        def test_reject_missing_node(self):
            folder = self.altered("nodes.csv",lambda data: data.pop())
            with self.assertRaisesRegex(ValueError,"incomplete shared node"):
                verify(folder,4)

        def test_reject_relabelled_duplicate_tet(self):
            def edit(data):
                data[1] = list(reversed(data[2]))
            with self.assertRaisesRegex(ValueError,"duplicate tetrahedron"):
                verify(self.altered("tetrahedra.csv",edit),4)

        def test_reject_different_tet_with_same_count_and_valid_ids(self):
            def edit(data):
                # All IDs are valid and distinct, but not one shared-mesh cell.
                data[1] = ["107", "114", "121", "128"]
            with self.assertRaisesRegex(ValueError,"different or duplicate tetrahedron"):
                verify(self.altered("tetrahedra.csv",edit),4)

        def test_reject_index_wrap_despite_recognized_offsets(self):
            def edit(data):
                # Grid stride is 5. These offsets have a valid pattern, but
                # their base at x-index 4 is not the origin of any brick.
                data[1] = [str(100+7*(125-i)) for i in (4,5,10,35)]
            with self.assertRaisesRegex(ValueError,"different or duplicate tetrahedron"):
                verify(self.altered("tetrahedra.csv",edit),4)

        def test_reject_missing_tet(self):
            with self.assertRaisesRegex(ValueError,"incomplete shared tetrahedron"):
                verify(self.altered("tetrahedra.csv",lambda data: data.pop()),4)

        def test_surface_only_map_matches_full_connectivity_reference(self):
            for n in (4,6,10):
                with self.subTest(size=n):
                    pts,cells = structured_wall(n)
                    self.assertEqual(expected_boundary(n),wall_boundary_faces(pts,cells,n))

        def test_reject_boundary_groups_with_same_total_face_count(self):
            def edit(data):
                data[1][0] = "xplus" if data[1][0] != "xplus" else "yplus"
            with self.assertRaisesRegex(ValueError,"boundary group"):
                verify(self.altered("boundary.csv",edit),4)

        def test_reject_unmatched_time_grid(self):
            def edit(data):
                data[1][1] = "0.01"
            with self.assertRaisesRegex(ValueError,"time-grid"):
                verify(self.altered("ledger.csv",edit),4)

        def test_reject_wrong_sources_despite_conservative_ledger(self):
            def edit(data):
                for row in data[1:]:
                    row[3] = float(row[3])+1.
                    row[4] = float(row[4])-1.
            with self.assertRaisesRegex(ValueError,"incorrect volumetric source"):
                verify(self.altered("ledger.csv",edit),4)

        def test_reject_field_with_uncoupled_ledger(self):
            def edit(data):
                row = next(row for row in data[1:] if float(row[1]) == 0.25)
                row[4] = float(row[4])+.001
            with self.assertRaisesRegex(ValueError,"field heat content"):
                verify(self.altered("nodes.csv",edit),4)

        def test_reject_nonfinite_node_temperature(self):
            def edit(data):
                data[1][4] = "NaN"
            with self.assertRaisesRegex(ValueError,"nonfinite"):
                verify(self.altered("nodes.csv",edit),4)

    result = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromTestCase(ResultControls))
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("runner",type=Path)
    p.add_argument("--packet",type=Path,help="write and audit an actual Toxal control packet instead")
    p.add_argument("--size",type=int,default=4)
    args = p.parse_args()
    if args.packet is None:
        raise SystemExit(controls(args.runner))
    print(json.dumps(native_packet(args.runner,args.packet,args.size),sort_keys=True,indent=2))
