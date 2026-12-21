"""Check two Robin caps crossing between inward and outward flow with a signed source."""
import argparse
import json
import math
from pathlib import Path
import tempfile

from verify_box_film_regimes import face_powers
from verify_thermal_project import near, require, solve

L, W, H, K = .5, .25, .125, 2.
A = W*H
H_LEFT, H_RIGHT = 4., 8.
AMBIENT_LEFT = 300.
GRIDS = ((6, 2, 3), (18, 2, 3))
SWITCHES = (-.0625, 0., .0625, .9375, 1., 1.0625)


def reference(source, fraction):
    # One-dimensional steady Fourier law: T''=-S/k. The derivative b at
    # x=0 fixes both surface powers via the source balance. The right
    # ambient is manufactured from the exact right Robin equation.
    b = fraction * source * L / K
    t0 = AMBIENT_LEFT + K*b/H_LEFT
    right_flux = source*L - K*b
    right_ambient = t0 + b*L - source*L*L/(2*K) - right_flux/H_RIGHT
    return b, t0, right_ambient, (A*K*b, A*right_flux)


def write_case(path, source, grid, right_ambient):
    nx, ny, nz = grid
    path.write_text(f"""TOXAL_PROJECT 1
project film-role-switch
geometry slab box {L} {W} {H}
mesh grid slab structured_tet {nx} {ny} {nz}
material solid isotropic {K}
study steady steady_heat grid solid
source steady {source}
solver steady cg ic0 3000 1e-13 1e-14
boundary steady slab xmin convection {H_LEFT} {AMBIENT_LEFT}
boundary steady slab xmax convection {H_RIGHT} {right_ambient}
end
""", encoding="ascii")


def check_powers(measured, exact, generation):
    # Net is necessary, not sufficient: check each signed Robin cap.
    near(math.fsum(measured), generation, 2e-8, "Sum of outward cap powers")
    for side, actual, expected in zip(("xmin","xmax"), measured, exact, strict=True):
        near(actual, expected, 2e-8, side + " signed cap power")
        if expected:
            require(actual*expected > 0, side + " has incorrect heat-flow direction")


def run(runner, workspace):
    report = {}
    rows = []
    path, vtk = workspace/"case.toxal", workspace/"field.vtk"
    for source in (128., -128.):
        for fraction in SWITCHES:
            pair = []
            b, t0, right_ambient, exact_power = reference(source, fraction)
            generation = source*A*L
            for grid in GRIDS:
                write_case(path, source, grid, right_ambient)
                data, (points, cells, temperatures, flux) = solve(runner, path, vtk)
                caps = face_powers(points, cells, temperatures, grid,
                                  ((H_LEFT, AMBIENT_LEFT), (H_RIGHT, right_ambient)))
                check_powers(caps, exact_power, generation)
                for key, expected in (("generated_W",generation), ("convection_out_W",generation),
                                      ("fixed_out_W",0.), ("neumann_out_W",0.), ("balance_defect_W",0.)):
                    near(data[key], expected, 2e-8, key)
                # Compare the piecewise-linear VTK field at tetrahedron
                # centroids against the continuous quadratic solution.
                errors = []
                gradients = []
                for cell, (qx,qy,qz) in zip(cells, flux, strict=True):
                    x = math.fsum(points[i][0] for i in cell)/4
                    expected_t = t0 + b*x - source*x*x/(2*K)
                    errors.append((math.fsum(temperatures[i] for i in cell)/4 - expected_t)**2)
                    gradients.append((qx-(source*x-K*b))**2 + qy*qy + qz*qz)
                rms = math.sqrt(math.fsum(errors)/len(cells))
                flux_rms = math.sqrt(math.fsum(gradients)/len(cells))
                pair.append((rms, flux_rms))
                rows.append(dict(source_W_m3=source, slope_fraction=fraction,
                                 nx=grid[0], right_ambient_K=right_ambient,
                                 exact_cap_W=exact_power, integrated_cap_W=caps,
                                 generation_W=generation, centroid_temperature_rms_K=rms,
                                 cell_flux_rms_W_m2=flux_rms,
                                 aggregate_balance_defect_W=data["balance_defect_W"]))
            require(pair[1][0] < 0.01 and pair[1][1] < 0.75 and
                    pair[1][0] < pair[0][0]/5 and pair[1][1] < pair[0][1]/2.5,
                    f"Unexpected centroid or cell-flux convergence for this slab family: {pair}")
    # A control that leaves the exact same generated and external signed
    # power in the ledger but corrupts which physical cap receives it.
    control = next(r for r in rows if r["source_W_m3"]==128. and
                   r["slope_fraction"]==SWITCHES[0] and r["nx"]==GRIDS[-1][0])
    a,b = control["integrated_cap_W"]
    moved = (a+0.25,b-0.25)
    near(math.fsum(moved),math.fsum((a,b)),1e-14,"Mutant preserves aggregate power")
    try:
        check_powers(moved,control["exact_cap_W"],control["generation_W"])
    except AssertionError as error:
        report["wrong_cap_control"] = {"caught":True,"error":str(error),"mutated_cap_W":moved}
    else:
        raise AssertionError("Wrong cap escaped signed acceptance")
    report["cases"] = rows
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as workspace:
        print(json.dumps(run(args.runner.resolve(),Path(workspace)),indent=2,allow_nan=False))
