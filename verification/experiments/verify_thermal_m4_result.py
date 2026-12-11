#!/usr/bin/env python3
"""Validate portable, untimed output for the shared transient M4 slab fixture."""

import argparse
import csv
import json
import math
import re
from pathlib import Path

from run_thermal_m4_baseline import need, wall_points, wall_tet_offsets, wall_tetrahedra
from run_thermal_m4_transient import (
    C, ENERGY_SCALE, HORIZON, L, STEPS, T0, TEMP_SCALE, VOLUME, WALL_NAMES,
    caps, exact_heat, exact_temperature,
)

NODE_HEADERS = ("node", "x_m", "y_m", "z_m", "temperature_k")
CELL_HEADERS = ("n1", "n2", "n3", "n4")
FACE_HEADERS = ("group", "n1", "n2", "n3")
LEDGER_HEADERS = ("step", "time_s", "heat_content_j", "source_in_j", "wall_in_j")
COORD_TOL = 2e-12
CLOSURE_TOL = 2e-8
SOURCE_TOL = 2e-9


def rows(path, headers):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        need(next(reader, None) == list(headers), f"{path.name}: unexpected CSV header")
        for lineno, row in enumerate(reader, 2):
            need(len(row) == len(headers), f"{path.name}:{lineno}: wrong column count")
            yield row


def integer(token):
    need(re.fullmatch(r"0|[1-9][0-9]{0,17}", token) is not None, "invalid numeric identifier")
    return int(token)


def finite(token):
    value = float(token)
    need(math.isfinite(value), "nonfinite numerical output")
    return value


def grid_index(xyz, n, reference):
    indices = []
    for x in xyz:
        need(-COORD_TOL <= x <= L + COORD_TOL, "node lies outside the shared domain")
        i = round(x*n/L)
        need(0 <= i <= n, "node lies outside the shared grid")
        need(abs(x-reference[i][0]) <= COORD_TOL, "coordinate differs from the shared grid")
        indices.append(i)
    x, y, z = indices
    size = n+1
    return x+size*(y+size*z)


def read_nodes(packet, n, reference):
    mapping = {}
    temperatures = {}
    for node, x, y, z, temperature in rows(packet/"nodes.csv", NODE_HEADERS):
        number = integer(node)
        position = grid_index(tuple(map(finite, (x,y,z))), n, reference)
        need(number not in mapping and position not in temperatures, "duplicate node or coordinate")
        mapping[number] = position
        temperatures[position] = finite(temperature)
    need(len(mapping) == len(reference), "incomplete shared node set")
    return mapping, temperatures


def keys(row, mapping):
    try:
        cell = tuple(sorted(mapping[integer(x)] for x in row))
    except KeyError as exc:
        raise ValueError("unknown connectivity node identifier") from exc
    need(len(set(cell)) == len(cell), "degenerate connectivity")
    return cell


def audit_ledger(packet, n, p1_heat):
    prior = exact_heat(0.)
    source_total = wall_total = peak_heat = peak_wall = peak_closure = 0.
    count = 0
    for count, row in enumerate(rows(packet/"ledger.csv", LEDGER_HEADERS), 1):
        step, t, heat, source, wall = row
        t, heat, source, wall = map(finite, (t,heat,source,wall))
        need(count <= STEPS and integer(step) == count and t == count*HORIZON/STEPS,
             "ledger time-grid mismatch")
        need(abs(source-ENERGY_SCALE/STEPS) <= SOURCE_TOL and wall < 0.,
             "incorrect volumetric source or heat-exchange direction")
        closure = abs(heat-prior-source-wall)
        need(closure <= CLOSURE_TOL, "per-step first-law gate failed")
        source_total += source
        wall_total += wall
        exact = exact_heat(t)
        peak_heat = max(peak_heat, abs(heat-exact))
        peak_wall = max(peak_wall, abs(wall_total-(exact-exact_heat(0.)-ENERGY_SCALE*count/STEPS)))
        peak_closure = max(peak_closure, closure)
        prior = heat
    need(count == STEPS, "incomplete ledger")
    need(abs(source_total-ENERGY_SCALE) <= SOURCE_TOL, "incorrect cumulative volumetric source")
    need(peak_heat <= caps(n)[1] and peak_wall <= caps(n)[1], "independent heat-history gate failed")
    need(abs(p1_heat-prior) <= CLOSURE_TOL, "final field heat content disagrees with ledger")
    return {"max_heat_error_j":peak_heat, "max_wall_error_j":peak_wall,
            "max_step_closure_j":peak_closure, "source_j":source_total,
            "wall_in_j":wall_total, "p1_heat_content_j":p1_heat}


def audit_tetrahedra(packet, n, mapping):
    size = n+1
    seen = bytearray(n**3)
    offsets = {tuple(sorted(tet)):1 << i for i,tet in enumerate(wall_tet_offsets(size))}
    count = 0
    for row in rows(packet/"tetrahedra.csv", CELL_HEADERS):
        cell = keys(row, mapping)
        v = cell[0]
        plane, x = divmod(v, size)
        z, y = divmod(plane, size)
        bit = offsets.get((0, cell[1]-v, cell[2]-v, cell[3]-v), 0)
        need(bit and x < n and y < n and z < n, "different or duplicate tetrahedron")
        brick = x+n*(y+n*z)
        need(not seen[brick] & bit, "different or duplicate tetrahedron")
        seen[brick] |= bit
        count += 1
    # Each marked bit is unique and refers to an in-domain expected tetrahedron.
    need(count == 6*n**3, "incomplete shared tetrahedron set")


def expected_boundary(n):
    # Each boundary square uses its lower-to-upper diagonal.
    size = n+1
    strides = (1, size, size*size)
    faces = {}
    for axis, normal in enumerate(strides):
        u,v = (d for d in strides if d != normal)
        for side in range(2):
            tag = 2*axis+side
            for i in range(n):
                for j in range(n):
                    a = side*n*normal+i*u+j*v
                    b = a+u+v
                    faces[(a,a+u,b)] = tag
                    faces[(a,a+v,b)] = tag
    return faces


def verify(packet, n):
    need(type(n) is int and 4 <= n <= 48 and n % 2 == 0, "unsupported shared mesh size")
    pts = wall_points(n)
    mapping, temperature = read_nodes(packet, n, pts)
    audit_tetrahedra(packet, n, mapping)

    faces = expected_boundary(n)
    for group, *row in rows(packet/"boundary.csv", FACE_HEADERS):
        face = keys(row, mapping)
        tag = faces.pop(face, None)
        need(tag is not None and group == WALL_NAMES[tag], "incorrect or duplicate boundary group face")
    need(not faces, "incomplete shared boundary groups")

    reference_plane = [exact_temperature(x, HORIZON) for x,_,_ in pts[:n+1]]
    err = max(abs(temperature[i]-reference_plane[i%(n+1)]) for i in range(len(pts)))
    need(err <= caps(n)[0], "independent all-node temperature gate failed")
    need(all(abs(temperature[i]-T0) <= 2e-9 for i,(x,y,z) in enumerate(pts) if x in (0.,L)),
         "fixed wall temperature gate failed")
    cells = 6*n**3
    p1_heat = C*VOLUME*math.fsum(
        math.fsum(temperature[j] for j in tet)*.25 for tet in wall_tetrahedra(n))/cells
    return {"fixture":"Toxal-M4-transient-fixed-wall-P1-v1", "mesh_match":True,
            "nodes":len(pts), "tetrahedra":cells, "reference_free_nodes":(n-1)*(n+1)**2,
            "coordinate_tolerance_m":COORD_TOL, "max_temperature_error_k":err,
            "normalized_temperature_error":err/TEMP_SCALE,
            "result_packet_verified":True, "runtime_verified":False, **audit_ledger(packet,n,p1_heat)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packet", type=Path)
    parser.add_argument("--size", type=int, required=True)
    args = parser.parse_args()
    try:
        receipt = verify(args.packet,args.size)
    except (ValueError, OSError, csv.Error) as exc:
        parser.exit(1, f"result rejected: {exc}\n")
    print(json.dumps(receipt,sort_keys=True,indent=2))


if __name__ == "__main__":
    main()
