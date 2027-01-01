"""Read the native imported-mesh thermal report and its paired VTK file."""

from array import array
from dataclasses import dataclass

from .mesh_inspection import _reals, _uint
from .process_capture import SOLVE_STDOUT_LIMIT


_KEYS = ("nodes", "tetrahedra", "iterations", "residual", "min_K", "max_K",
         "balance_defect_W", "max_free_residual_W")


@dataclass(frozen=True)
class MeshSummary:
    nodes: int
    tetrahedra: int
    iterations: int
    residual: float
    min_k: float
    max_k: float
    balance_defect_w: float
    max_free_residual_w: float

    @classmethod
    def read(cls, payload):
        if len(payload) > SOLVE_STDOUT_LIMIT:
            raise ValueError("Oversized imported-mesh solver summary.")
        records = payload.decode("ascii").splitlines()
        if len(records) != 9 or records[0] != "TOXAL_MESH_RESULT 1":
            raise ValueError("Unsupported imported-mesh solver summary.")
        values = []
        for i, (key, record) in enumerate(zip(_KEYS, records[1:])):
            name, sep, value = record.partition(" ")
            if not sep or name != key:
                raise ValueError("Unexpected imported-mesh solver summary record.")
            values.append(_uint(value) if i < 3 else _reals(value, 1)[0])
        result = cls(*values)
        if (not 1 <= result.tetrahedra <= 196_608 or
                not 4 <= result.nodes <= result.tetrahedra * 4 or
                result.iterations > 10_000 or result.residual < 0 or
                result.max_free_residual_w < 0 or not 0 <= result.min_k <= result.max_k):
            raise ValueError("Inconsistent imported-mesh solver summary.")
        return result


@dataclass(frozen=True)
class MeshField:
    xyz: memoryview
    temperature: memoryview
    material: memoryview
    heat_flux: memoryview

    def probe(self, i):
        if not 0 <= i < len(self.temperature):
            raise IndexError("Node index is out of range.")
        return tuple(self.xyz[i*3:i*3+3]), self.temperature[i]

    def probe_cell(self, i):
        if not 0 <= i < len(self.material):
            raise IndexError("Cell index is out of range.")
        return self.material[i], tuple(self.heat_flux[i*3:i*3+3])

    @classmethod
    def read(cls, path, summary):
        return cls._decode(path, summary, retain=True)

    @classmethod
    def validate(cls, path, summary):
        """Apply the same checks without retaining values a replay never uses."""
        cls._decode(path, summary, retain=False)

    @classmethod
    def _decode(cls, path, summary, *, retain):
        n, cells = summary.nodes, summary.tetrahedra
        with path.open(encoding="ascii") as src:
            def line():
                value = src.readline(512)
                if not value.endswith("\n") or len(value) == 512:
                    raise ValueError("Truncated or overlong imported-mesh VTK record.")
                return value[:-1]

            def expect(value):
                if line() != value:
                    raise ValueError(f"Expected imported-mesh VTK record {value!r}.")

            for header in ("# vtk DataFile Version 3.0", "TOXAL P1 tetrahedral scalar result",
                           "ASCII", "DATASET UNSTRUCTURED_GRID", f"POINTS {n} double"):
                expect(header)
            xyz = array("d")
            for _ in range(n):
                values = _reals(line(), 3)
                if retain:
                    xyz.extend(values)
            expect(f"CELLS {cells} {5*cells}")
            used = bytearray(n)
            for _ in range(cells):
                words = line().split()
                if len(words) != 5 or words[0] != "4":
                    raise ValueError("Invalid tetrahedral connectivity.")
                ids = tuple(map(_uint, words[1:]))
                if len(set(ids)) != 4 or any(i >= n for i in ids):
                    raise ValueError("Invalid tetrahedral node index.")
                for i in ids:
                    used[i] = 1
            if not all(used):
                raise ValueError("Imported-mesh VTK contains unreferenced nodes.")
            expect(f"CELL_TYPES {cells}")
            for _ in range(cells):
                expect("10")
            expect(f"POINT_DATA {n}")
            expect("SCALARS temperature double 1")
            expect("LOOKUP_TABLE default")
            t = array("d", (_reals(line(), 1)[0] for _ in range(n)))
            if (min(t), max(t)) != (summary.min_k, summary.max_k):
                raise ValueError("VTK temperatures disagree with the solver summary.")
            expect(f"CELL_DATA {cells}")
            expect("SCALARS material_id int 1")
            expect("LOOKUP_TABLE default")
            material = array("i")
            for _ in range(cells):
                tag = _uint(line())
                if tag > 2_147_483_647:
                    raise ValueError("Invalid volume tag.")
                if retain:
                    material.append(tag)
            expect("VECTORS heat_flux double")
            heat_flux = array("d")
            for _ in range(cells):
                values = _reals(line(), 3)
                if retain:
                    heat_flux.extend(values)
            if src.read(1):
                raise ValueError("Unexpected trailing imported-mesh VTK data.")
        if not retain:
            return None
        return cls(memoryview(xyz.tobytes()).cast("d"), memoryview(t.tobytes()).cast("d"),
                   memoryview(material.tobytes()).cast("i"), memoryview(heat_flux.tobytes()).cast("d"))
