"""No-Qt installation-smoke protocol tests; native replay lives separately."""
from pathlib import Path
import os
import tempfile
import unittest
from unittest.mock import patch
from toxal_desktop.solver_smoke import _WALLS, _parse_summary, _bounded, _check_field
from toxal_desktop import install_check


def summary(case):
    q=case.flux
    p=q*case.dimensions[1]*case.dimensions[2]
    cold=case.ambient+q/case.film
    return ("TOXAL_RESULT 1\n"
            f"project {case.name}\nstudy steady\nnodes {case.nodes}\ntetrahedra {case.cells}\n"
            "iterations 4\ninitial_residual 10\nresidual 1e-12\n"
            f"min_K {min(cold,case.inlet)}\nmax_K {max(cold,case.inlet)}\n"
            f"generated_W 0\nneumann_out_W 0\nconvection_out_W {p}\nfixed_out_W {-p}\n"
            "balance_defect_W 0\nmax_free_residual_W 1e-12\n").encode()


class FunctionalSmokeTests(unittest.TestCase):
    def test_distinct_heat_flow(self):
        a,b=_WALLS
        self.assertGreater(a.flux,0)
        self.assertLess(b.flux,0)
        for case in _WALLS:
            self.assertEqual(_parse_summary(summary(case),case)["nodes"],case.nodes)

    def test_summary_mutations(self):
        case=_WALLS[0];data=summary(case)
        rows=[
            data.replace(b"project install-hot-wall",b"project other"),
            data.replace(b"nodes 45",b"nodes 44"),
            data.replace(b"tetrahedra 96",b"tetrahedra 95"),
            data.replace(b"iterations 4",b"iterations 2001"),
            data.replace(b"residual 1e-12",b"residual -1e-12"),
            data.replace(b"residual 1e-12",b"residual NaN"),
            data.replace(b"residual 1e-12",b"residual 1.0"),
            data.replace(b"fixed_out_W -75.0",b"fixed_out_W 75.0"),
            data.replace(b"convection_out_W 75.0",b"convection_out_W 70.0"),
            data.replace(b"min_K 325.0",b"min_K 330.0"),
            data+b"extra x\n",b"TOXAL_RESULT 2\n"+data.split(b"\n",1)[1],
        ]
        for j,mut in enumerate(rows):
            with self.subTest(j=j):
                self.assertNotEqual(data,mut)
                with self.assertRaises(ValueError):_parse_summary(mut,case)

    def test_bounded_missing_oversized_and_symlink(self):
        with tempfile.TemporaryDirectory() as work:
            f=Path(work)/"artifact"
            with self.assertRaises(ValueError):_bounded(f,5)
            f.write_bytes(b"123456")
            with self.assertRaises(ValueError):_bounded(f,5)
            self.assertEqual(_bounded(f,6),b"123456")
            if os.name!="nt":
                link=f.with_name("link");link.symlink_to(f)
                with self.assertRaises(ValueError):_bounded(link,6)

    def test_reject_truncated_field(self):
        with self.assertRaises(ValueError):_check_field(b"",_WALLS[0])
        with self.assertRaises(ValueError):_check_field(b"# vtk DataFile Version 3.0\nTOXAL P1 tetrahedral scalar result\nASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS 45 double\n",_WALLS[0])

    def test_version_success_without_functional_success_is_failure(self):
        with patch.object(install_check,"probe_runner",return_value=(True,"toxal-run 0.8.0")), \
             patch("toxal_desktop.solver_smoke.verify_installed_solver",side_effect=ValueError("wrong output")):
            self.assertFalse(install_check.check_solver("trusted-path"))

    def test_invalid_version_never_executes_smoke(self):
        with patch.object(install_check,"probe_runner",return_value=(False,"invalid")), \
             patch("toxal_desktop.solver_smoke.verify_installed_solver") as smoke:
            self.assertFalse(install_check.check_solver("invalid"))
            smoke.assert_not_called()


if __name__ == "__main__":
    unittest.main()
