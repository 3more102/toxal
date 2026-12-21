"""Verify two signed sources and two convection films on nonuniform tetrahedra."""
import argparse
import csv
from itertools import combinations
import json
import math
from pathlib import Path
import subprocess
import tempfile

from verify_tagged_conduction_3d import quadrature, read_balance, read_fields, write_wall

SCALES = (1.0, 0.7, 0.45)
AREA = SCALES[1] * SCALES[2]
K = (2.0, 8.0)
SOURCE = (180.0, -90.0)
FILM = (9.0, 23.0)
AMBIENT = (296.0, 289.0)
HALF = 0.5


def oracle(sources=SOURCE):
    ql, qr = sources
    hl, hr = FILM
    al, ar = AMBIENT
    kl, kr = K
    generation = HALF * (ql + qr)
    resistance = HALF * (1 / kl + 1 / kr)
    source_drop = ql * HALF**2 / (2 * kl) + (ql + qr / 2) * HALF**2 / kr
    q0 = (al - ar - source_drop - generation / hr) / (1 / hl + resistance + 1 / hr)
    t0 = al - q0 / hl
    qm = q0 + ql * HALF
    tm = t0 - (q0 * HALF + ql * HALF**2 / 2) / kl

    def field(x):
        if x <= HALF:
            return t0 - (q0 * x + ql * x * x / 2) / kl, q0 + ql * x
        d = x - HALF
        return tm - (qm * d + qr * d * d / 2) / kr, qm + qr * d

    return field, (-AREA * q0, AREA * (q0 + generation)), AREA * generation


def make_mesh(path, n, amplitude):
    sizes = (n, n // 2, n // 2)
    write_wall(path, *sizes)
    lines = path.read_text(encoding="ascii").splitlines()
    begin, end = lines.index("$Nodes") + 2, lines.index("$EndNodes")
    for row in range(begin, end):
        node, *xyz = lines[row].split()
        i, j, k = (round(float(u) * m) for u, m in zip(xyz, sizes))
        new = []
        for axis, (u, m, length) in enumerate(zip((i, j, k), sizes, SCALES)):
            on_plane = u in (0, m) or (axis == 0 and u * 2 == m)
            shift = 0.0 if on_plane else amplitude * math.sin(29*i + 23*j + 19*k + 13*axis)
            new.append(length * ((u + shift) / m))
        lines[row] = node + " " + " ".join(format(v, ".17g") for v in new)
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


def subtract(a, b):
    return tuple(x-y for x,y in zip(a,b))


def evaluate(vtk, injected):
    points, cells, temperature, flux, heat_sources = read_fields(vtk, require_heat_generation=True)
    field, powers, generated = oracle()
    samples = tuple(quadrature())
    determinants, temp_squares, flux_squares = [], [], []
    walls = ({}, {})
    for cell, actual, heat in zip(cells, flux, heat_sources, strict=True):
        vertices = [points[i] for i in cell]
        xs = [p[0] for p in vertices]
        ts = [temperature[i] for i in cell]
        if heat != injected[int(min(xs) >= HALF)]:
            raise ValueError("Exported signed source does not match its physical volume")
        ab, ac, ad = (subtract(p, vertices[0]) for p in vertices[1:])
        det = abs(math.fsum(x*y for x,y in zip(ab,cross(ac,ad))))
        if det < 1e-15:
            raise ValueError("Degenerate tetrahedron in fixture")
        determinants.append(det)
        for shape, weight in samples:
            x = sum(b*v for b,v in zip(shape,xs))
            t = sum(b*v for b,v in zip(shape,ts))
            exact_t, exact_q = field(x)
            temp_squares.append(det * weight * (t-exact_t)**2)
            flux_squares.append(det * weight * ((actual[0]-exact_q)**2 + actual[1]**2 + actual[2]**2))
        for side, plane in enumerate((0.0, 1.0)):
            for face in combinations(cell,3):
                if all(points[i][0] == plane for i in face):
                    key = tuple(sorted(face))
                    if key in walls[side]:
                        raise ValueError("Duplicated triangular cap face")
                    a,b,c = [points[i] for i in face]
                    face_area = math.hypot(*cross(subtract(b,a),subtract(c,a)))/2
                    walls[side][key] = face_area
    volume = math.fsum(determinants)/6
    if not math.isclose(volume, AREA, abs_tol=1e-13):
        raise ValueError("Irregular fixture does not preserve box volume")
    film_watts = []
    for side, faces in enumerate(walls):
        if not math.isclose(math.fsum(faces.values()), AREA, abs_tol=1e-13):
            raise ValueError("Cap triangles do not cover exactly one film")
        film_watts.append(math.fsum(
            area*FILM[side]*(math.fsum(temperature[i] for i in face)/3-AMBIENT[side])
            for face,area in faces.items()))
    return dict(nodes=len(points), tetrahedra=len(cells),
                relative_volume_spread=max(determinants)/min(determinants),
                temperature_l2_K=math.sqrt(math.fsum(temp_squares)/volume),
                heat_flux_l2_W_m2=math.sqrt(math.fsum(flux_squares)/volume),
                left_film_W=film_watts[0], right_film_W=film_watts[1],
                max_film_error_W=max(abs(a-b) for a,b in zip(film_watts,powers)),
                oracle_generated_W=generated)


def run(exe, root):
    rows=[]
    jobs=[(name,n,amplitude,SOURCE) for name,amplitude in (("regular",0.0),("irregular",0.12))
          for n in (4,8,16)]
    jobs.append(("swapped_sources_control",16,0.12,SOURCE[::-1]))
    for name,n,amplitude,sources in jobs:
        mesh, vtk = (root/f"{name}-{n}.{suffix}" for suffix in ("msh","vtk"))
        make_mesh(mesh,n,amplitude)
        cmd=[str(exe),str(mesh),"--material","11",str(K[0]),"--material","22",str(K[1]),
             "--heat-source","11",str(sources[0]),"--heat-source","22",str(sources[1]),
             "--convection","101",str(FILM[0]),str(AMBIENT[0]),
             "--convection","102",str(FILM[1]),str(AMBIENT[1]),
             "--vtk",str(vtk),"--balance-report"]
        call=subprocess.run(cmd,capture_output=True,text=True,check=True,timeout=40)
        fem=read_balance(call.stdout)
        row=dict(case=name,n=n,**evaluate(vtk,sources),native_signed_defect_W=fem["defect"])
        if (abs(fem["source"]-row["oracle_generated_W"])>1e-8 or abs(fem["defect"])>1e-7 or
                abs(fem["robin"]-row["left_film_W"]-row["right_film_W"])>1e-7 or
                abs(fem["neumann"])+abs(fem["constraint"])>1e-10):
            raise ValueError(f"Independent balance check failed: {row}")
        rows.append(row)
    return rows


def verify(rows):
    for name in ("regular","irregular"):
        coarse,middle,fine=(r for r in rows if r["case"]==name)
        for key, minimum in (("temperature_l2_K",1.65),("heat_flux_l2_W_m2",0.85)):
            if min(math.log2(a[key]/b[key]) for a,b in ((coarse,middle),(middle,fine))) < minimum:
                raise ValueError(f"Convergence regression for {name}: {key}")
        if fine["temperature_l2_K"]>0.08 or fine["heat_flux_l2_W_m2"]>5:
            raise ValueError("Fine-grid error outside the analytical acceptance band")
        if fine["max_film_error_W"]>0.1 or (name=="irregular" and fine["relative_volume_spread"]<1.35):
            raise ValueError("Film balance or irregularity gate missed")
    bad=rows[-1]
    if min(bad["temperature_l2_K"],bad["heat_flux_l2_W_m2"],bad["max_film_error_W"])<1:
        raise ValueError("Balanced but incorrectly tagged negative control escaped")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("executable", type=Path)
    p.add_argument("--out",type=Path)
    args=p.parse_args()
    with tempfile.TemporaryDirectory() as scratch:
        rows=run(args.executable.resolve(),Path(scratch))
    data=dict(exact_film_out_W=oracle()[1],exact_generated_W=oracle()[2],rows=rows)
    print(json.dumps(data,indent=2))
    verify(rows)
    if args.out:
        args.out.mkdir(parents=True,exist_ok=True)
        (args.out/"summary.json").write_text(json.dumps(data,indent=2)+"\n")
        with (args.out/"rows.csv").open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
