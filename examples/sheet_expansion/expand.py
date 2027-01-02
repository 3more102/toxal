"""Project a checked toxal-pcb JSON result to a homogeneous free solid."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "pcb_sheet"))
from compare import load, save, unique_object

MATERIAL = ("thickness_m", "young_Pa", "poisson", "alpha_per_K", "stress_free_C")


def overlaps(source, target):
    """Integer overlaps in units of 1/(source*target) of the full span."""
    for i in range(target):
        a, b = i*source, (i+1)*source
        yield [(j, min(b, (j+1)*target) - max(a, j*target))
               for j in range(a//target, (b-1)//target + 1)]


def project(field, nx, ny, mx, my):
    xs = list(overlaps(nx, mx))
    return [math.fsum(field[j*nx+i] * (wx*wy) for j, wy in row for i, wx in col)/(nx*ny)
            for row in overlaps(ny, my) for col in xs]


def expand(program, sheet, material, mesh):
    data, digest = load(sheet)
    with material.open("rb") as stream:
        raw = stream.read(4097)
    if len(raw) > 4096:
        raise ValueError("material file exceeds 4 KiB")
    mat = json.loads(raw.decode("utf8"), object_pairs_hook=unique_object)
    if (not isinstance(mat, dict) or set(mat) != set(MATERIAL)
            or any(type(v) not in (int, float) or not math.isfinite(v) for v in mat.values())):
        raise ValueError("expected five finite material values")
    mx, my, mz = mesh
    if not (1 <= mx <= 16 and 1 <= my <= 16 and 1 <= mz <= 4):
        raise ValueError("mechanical mesh must lie between 1x1x1 and 16x16x4")
    nx, ny = data["nx"], data["ny"]
    width, height = data["width_m"], data["height_m"]
    cells = project(data["temperature_C"], nx, ny, mx, my)
    mean = math.fsum(data["temperature_C"])/(nx*ny)
    if not math.isclose(mean, math.fsum(cells)/(mx*my), abs_tol=1e-12, rel_tol=1e-14):
        raise ValueError("temperature projection changed the mean")
    values = [*mesh, width, height, *(mat[k] for k in MATERIAL), *cells]
    run = subprocess.run([str(program.resolve())], input=" ".join(map(str, values)) + "\n",
                         capture_output=True, text=True, timeout=60)
    if run.returncode:
        raise ValueError(run.stderr.strip() or "solver failed")
    result = json.loads(run.stdout, object_pairs_hook=unique_object)
    if (len(result["tetrahedra"]) != 6*mx*my*mz or len(result["nodes_m"]) != (mx+1)*(my+1)*(mz+1)
            or result["final_residual_N"] > 1.01e-10*result["initial_residual_N"]
            or not math.isclose(math.fsum(result["delta_K"])/len(result["delta_K"]),
                                mean - mat["stress_free_C"], abs_tol=1e-12)):
        raise ValueError("solver output failed consistency checks")
    return {"schema": "TOXAL_SHEET_EXPANSION_1", "sheet_sha256": digest,
            "sheet_grid": [nx, ny], "solid_grid": mesh, "material": mat,
            "sheet_mean_C": mean, "size_m": [width, height, mat["thickness_m"]], **result}


def write_vtk(out, result):
    nodes, cells = result["nodes_m"], result["tetrahedra"]

    def tuples(rows):
        for row in rows:
            out.write(" ".join(map(str, row)) + "\n")

    out.write("# vtk DataFile Version 3.0\nToxal free thermal expansion\nASCII\n")
    out.write(f"DATASET UNSTRUCTURED_GRID\nPOINTS {len(nodes)} double\n")
    tuples(nodes)
    out.write(f"CELLS {len(cells)} {5*len(cells)}\n")
    tuples([4, *row] for row in cells)
    out.write(f"CELL_TYPES {len(cells)}\n" + "10\n"*len(cells))
    out.write(f"POINT_DATA {len(nodes)}\nVECTORS displacement_m double\n")
    tuples(result["displacement_m"])
    out.write(f"CELL_DATA {len(cells)}\n")
    for key in ("delta_K", "von_mises_Pa"):
        out.write(f"SCALARS {key} double 1\nLOOKUP_TABLE default\n")
        tuples([v] for v in result[key])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("sheet", type=Path)
    parser.add_argument("--material", required=True, type=Path)
    parser.add_argument("--mesh", nargs=3, type=int, default=[8, 6, 2], metavar=("MX", "MY", "MZ"))
    parser.add_argument("--vtk", type=Path)
    args = parser.parse_args()
    try:
        if args.vtk and args.vtk.resolve() in {p.resolve() for p in (args.sheet, args.material, args.solver)}:
            raise ValueError("VTK output must differ from inputs")
        result = expand(args.solver, args.sheet, args.material, args.mesh)
        payload = json.dumps(result, allow_nan=False, separators=(",", ":"))
        if args.vtk:
            save(args.vtk, lambda out: write_vtk(out, result))
        print(payload)
    except (OSError, ValueError, OverflowError, RecursionError, subprocess.TimeoutExpired) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
