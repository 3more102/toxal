"""Compare two toxal-pcb result grids in a self-contained browser report."""

import argparse
import csv
import hashlib
import html
import json
import math
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile

GRID = ("nx", "ny", "width_m", "height_m")
FIELDS = ("baseline_C", "candidate_C", "candidate_minus_baseline_K")


def unique_object(items):
    obj = dict(items)
    if len(obj) != len(items):
        raise ValueError("duplicate JSON key")
    return obj


def validate(data):
    """Admit the numeric subset of the sheet CLI contract used for comparison."""
    if not isinstance(data, dict):
        raise ValueError("expected a result object")

    def check(name, value, low, high, integer=False):
        if (type(value) not in (int, float) or (integer and type(value) is not int)
                or not low <= value <= high or not math.isfinite(value)):
            raise ValueError(f"invalid {name}")

    for key in ("nx", "ny"):
        check(key, data.get(key), 1, 256, integer=True)
    for key in ("width_m", "height_m"):
        check(key, data.get(key), .0001, 2)
    check("ambient_C", data.get("ambient_C"), 0, 150)
    check("cg_iterations", data.get("cg_iterations"), 0, 320000, integer=True)
    check("component_W", data.get("component_W"), 0, 5e8)
    check("joule_W", data.get("joule_W"), 0, 2e8)
    power = data["component_W"] + data["joule_W"]
    limit = 1e-13 + power * 1e-8
    check("balance_W", data.get("balance_W"), -limit, limit)

    cells = data["nx"] * data["ny"]
    temperatures = data.get("temperature_C")
    residuals = data.get("coupled_residual_W")
    if not isinstance(temperatures, list) or len(temperatures) != cells:
        raise ValueError("grid length does not match dimensions")
    for value in temperatures:
        check("temperature_C", value, data["ambient_C"] - 1e-7, 300)
    if not isinstance(residuals, list) or not 1 <= len(residuals) <= 80:
        raise ValueError("missing or invalid residual history")
    for value in residuals:
        check("coupled_residual_W", value, 0, sys.float_info.max)
    check("final residual", residuals[-1], 0, 1e-15 + power * 1e-10)
    # Ignore future metadata. Only validated numbers and arrays enter the script.
    return {key: data[key] for key in (*GRID, "ambient_C", "component_W", "joule_W",
                                      "cg_iterations", "balance_W", "temperature_C",
                                      "coupled_residual_W")}


def load(path):
    with path.open("rb") as handle:
        raw = handle.read(4_194_305)
    if len(raw) > 4_194_304:
        raise ValueError(f"{path}: exceeds 4 MiB")
    try:
        data = validate(json.loads(raw.decode("utf8"), object_pairs_hook=unique_object))
    except (ValueError, RecursionError) as exc:
        raise ValueError(f"{path}: {exc}") from exc
    return data, hashlib.sha256(raw).hexdigest()


def compare(a, b):
    if any(a[k] != b[k] for k in GRID):
        raise ValueError("different mesh or dimensions, comparison requires aligned grids")
    return [y - x for x, y in zip(a["temperature_C"], b["temperature_C"])]


def write_csv(out, grid, arrays):
    writer = csv.writer(out, lineterminator="\n")
    nx, ny = grid["nx"], grid["ny"]
    writer.writerow(["ix", "iy", "x_m", "y_m", *FIELDS])
    for i, values in enumerate(zip(*arrays)):
        x, y = i % nx, i // nx
        writer.writerow([x, y, (x + .5) * grid["width_m"] / nx,
                         (y + .5) * grid["height_m"] / ny, *values])


def write_vtk(out, grid, arrays):
    nx, ny = grid["nx"], grid["ny"]
    out.write("# vtk DataFile Version 3.0\nToxal PCB sheet comparison\nASCII\n")
    out.write(f"DATASET STRUCTURED_POINTS\nDIMENSIONS {nx+1} {ny+1} 1\nORIGIN 0 0 0\n")
    out.write(f'SPACING {grid["width_m"]/nx} {grid["height_m"]/ny} 1\n')
    out.write(f"CELL_DATA {nx*ny}\n")
    for name, array in zip(FIELDS, arrays):
        out.write(f"SCALARS {name} double 1\nLOOKUP_TABLE default\n")
        out.writelines(f"{value}\n" for value in array)


def report(a, b, sources):
    template = Path(__file__).with_name("comparison.html.in").read_text(encoding="utf8")
    payload = json.dumps([a, b], separators=(",", ":"), allow_nan=False)
    labels = "".join(f"<li>{role} · {html.escape(name)}<br><code>{digest}</code></li>"
                     for role, (name, digest) in zip(("A", "B"), sources))
    return template.replace("@@NUMBERS@@", payload).replace("@@SOURCES@@", labels)


def save(path, emit):
    stream = NamedTemporaryFile("w", encoding="utf8", newline="", dir=path.parent, delete=False)
    temp = Path(stream.name)
    try:
        with stream:
            emit(stream)
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("html", type=Path, help="output HTML report")
    parser.add_argument("--csv", type=Path, help="output cell-centred data table")
    parser.add_argument("--vtk", type=Path, help="output VTK structured points with cell arrays")
    args = parser.parse_args()
    try:
        paths = [p.resolve() for p in (args.html, args.csv, args.vtk) if p]
        if (len(paths) != len(set(paths))
                or {args.baseline.resolve(), args.candidate.resolve()}.intersection(paths)):
            raise ValueError("output paths must be distinct from each other and all inputs")
        a, ah = load(args.baseline)
        b, bh = load(args.candidate)
        arrays = a["temperature_C"], b["temperature_C"], compare(a, b)
        page = report(a, b, [(args.baseline.name, ah), (args.candidate.name, bh)])
        if args.csv:
            save(args.csv, lambda out: write_csv(out, a, arrays))
        if args.vtk:
            save(args.vtk, lambda out: write_vtk(out, a, arrays))
        save(args.html, lambda out: out.write(page))
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
