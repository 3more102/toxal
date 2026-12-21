"""Analytical regression for the stationary box heat ledger at very small ΔT."""
import argparse
import json
import math
from pathlib import Path
import tempfile

from verify_thermal_project import require, solve

def run(runner, root):
    result = []
    for label, low, high, ambient, h in (
        ("equilibrium", 300., 300., 300., 1e8),
        ("outward-one-ulp", 300., 300., math.nextafter(300., 0.), 1e8),
        ("inward-one-ulp", 300., 300., math.nextafter(300., math.inf), 1e8),
        ("aligned-gradient-control", 300., 304., 300., 12.),
    ):
        project = root / f"{label}.toxal"
        project.write_text(
            "TOXAL_PROJECT 1\nproject passive-box\ngeometry wall box 0.5 0.5 0.5\n"
            "mesh tets wall structured_tet 1 1 1\nmaterial homogeneous isotropic 2\n"
            "study steady steady_heat tets homogeneous\nsource steady 0\n"
            "solver steady cg jacobi 2000 1e-13 1e-14\n"
            f"boundary steady wall ymin temperature {low:.17g}\n"
            f"boundary steady wall ymax temperature {high:.17g}\n"
            f"boundary steady wall xmax convection {h:.17g} {ambient:.17g}\nend\n", encoding="ascii")
        measured, (nodes, _, values, vectors) = solve(runner, project, root / f"{label}.vtk")
        require(len(nodes) == 8 and all(t == (high if p[1] else low)
                                        for p,t in zip(nodes,values,strict=True)),
                f"{label}: fixed nodal temperatures changed")
        require(len(vectors) == 6, f"{label}: expected six tetrahedra")
        expected_vector = (0., -2.*(high-low)/0.5, 0.)
        require(all(math.dist(v,expected_vector) <= 1e-13 for v in vectors),
                f"{label}: Fourier flux changed")
        expected = 0.25 * h * (0.5*(low-ambient)+0.5*(high-ambient))
        keys = ("convection_out_W", "fixed_out_W", "balance_defect_W", "max_free_residual_W")
        expected_values = (expected, -expected, 0., 0.)
        tol = abs(expected)*2e-14
        result.append({"case":label,"expected_outward_W":expected,"tolerance_W":tol,
                       "measured":{k:measured[k] for k in keys},
                       "passed":all(abs(measured[k]-v) <= tol for k,v in zip(keys,expected_values,strict=True))})
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument("runner",type=Path)
    p.add_argument("--json",type=Path)
    args=p.parse_args()
    with tempfile.TemporaryDirectory() as workspace:
        data=run(args.runner,Path(workspace))
    encoded=json.dumps(data,indent=2,allow_nan=False)+"\n"
    if args.json:
        args.json.write_text(encoded,encoding="utf-8")
    print(encoded,end="")
    return 0 if all(x["passed"] for x in data) else 1

if __name__=="__main__":
    raise SystemExit(main())
