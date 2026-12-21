"""Covariance test for a nonaffine, mixed-boundary stationary box."""
import argparse
from itertools import permutations
import json
import math
from pathlib import Path
import tempfile

from verify_thermal_project import near, require, solve

LENGTHS = (.6, .35, .22)
DIVISIONS = (5, 4, 3)
TENSOR = ((2.6, .65, -.45), (.65, 3.8, .35), (-.45, .35, 1.8))
BOUNDARIES = (("temperature 322", "convection 11 295"),
              ("outward_flux -12", "convection 7 306"),
              ("outward_flux 20", "outward_flux -5"))
SOURCE = 53.
IDENTITY = (0, 1, 2)
POWERS = ("generated_W", "convection_out_W", "fixed_out_W", "neumann_out_W")


def model_text(order, *, wrong_tensor=False):
    tensor_order = IDENTITY if wrong_tensor else order
    matrix = [[TENSOR[i][j] for j in tensor_order] for i in tensor_order]
    coeffs = [matrix[0][0], matrix[1][1], matrix[2][2],
              matrix[0][1], matrix[0][2], matrix[1][2]]
    lengths = " ".join(str(LENGTHS[i]) for i in order)
    counts = " ".join(str(DIVISIONS[i]) for i in order)
    coeff = " ".join(map(str, coeffs))
    faces = "\n".join(
        f"boundary steady box {axis}{sign} {rule}"
        for axis, old in zip("xyz", order)
        for sign, rule in zip(("min", "max"), BOUNDARIES[old])
    )
    return f"""TOXAL_PROJECT 2
project axis-covariance
geometry box box {lengths}
mesh tets box structured_tet {counts}
material material anisotropic {coeff}
study steady steady_heat tets material
source steady {SOURCE}
solver steady cg ic0 3000 1e-13 1e-14
{faces}
end
"""


def in_reference_frame(position, order):
    out = [0., 0., 0.]
    for new, old in enumerate(order):
        out[old] = position[new]
    return tuple(out)


def canonical_field(data, order):
    positions, cells, temperatures, fluxes = data
    positions = [in_reference_frame(p, order) for p in positions]
    nodal = dict(zip(positions, temperatures))
    cells_by_position = {
        tuple(sorted(positions[i] for i in indices)): in_reference_frame(q, order)
        for indices, q in zip(cells, fluxes)
    }
    require(len(nodal) == len(positions), "Duplicate node coordinate")
    require(len(cells_by_position) == len(cells), "Duplicate tetrahedron")
    return nodal, cells_by_position


def compare(reference, result):
    ref_metric, (ref_nodes, ref_cells) = reference
    metric, (nodes, cells) = result
    require(nodes.keys() == ref_nodes.keys(), "Physical node sets differ")
    require(cells.keys() == ref_cells.keys(), "Physical tetrahedral sets differ")
    return {
        "max_delta_temperature_K": max(abs(nodes[p] - t) for p, t in ref_nodes.items()),
        "max_delta_flux_W_m2": max(math.dist(cells[c], q) for c, q in ref_cells.items()),
        "max_delta_power_W": max(abs(metric[k] - ref_metric[k]) for k in POWERS),
        "abs_balance_defect_W": abs(metric["balance_defect_W"]),
        "nodes": len(nodes),
        "tets": len(cells),
    }


def check_invariant(row):
    for key, tolerance in (("max_delta_temperature_K", 2e-8),
                           ("max_delta_flux_W_m2", 2e-7),
                           ("max_delta_power_W", 2e-8),
                           ("abs_balance_defect_W", 2e-8)):
        near(row[key], 0, tolerance, key)


def run(runner, work):
    def fixture(order, wrong=False):
        project, vtk = work / "box.toxal", work / "box.vtk"
        project.write_text(model_text(order, wrong_tensor=wrong), encoding="ascii")
        metric, data = solve(runner, project, vtk)
        near(metric["generated_W"], SOURCE * math.prod(LENGTHS), 2e-10, "Analytic source")
        prescribed = -12 * LENGTHS[0] * LENGTHS[2] + 15 * LENGTHS[0] * LENGTHS[1]
        near(metric["neumann_out_W"], prescribed, 2e-10, "Analytic prescribed power")
        return metric, canonical_field(data, order)

    reference = fixture(IDENTITY)
    rows = []
    for order in permutations(IDENTITY):
        row = dict(coordinates="".join("xyz"[i] for i in order),
                   **compare(reference, fixture(order)))
        check_invariant(row)
        rows.append(row)

    order = (2, 0, 1)
    negative = compare(reference, fixture(order, wrong=True))
    try:
        check_invariant(negative)
    except AssertionError:
        pass
    else:
        raise AssertionError("Unpermuted tensor negative control escaped")
    near(negative["abs_balance_defect_W"], 0, 2e-8, "Negative control still conserves heat")
    require(negative["max_delta_temperature_K"] > 0.1 and negative["max_delta_flux_W_m2"] > 1,
            "Negative control must show material disagreement")
    return dict(rows=rows, physical_reference_powers_W={k: reference[0][k] for k in POWERS},
                unmapped_tensor_control=negative)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        print(json.dumps(run(args.runner.resolve(), Path(directory)), indent=2, sort_keys=True))
