"""Exercise the installed-runner mesh inspection protocol without a CAD dependency."""

import math
from pathlib import Path
import subprocess
import sys
import tempfile


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def inspect(runner, mesh, *options):
    return subprocess.run(
        [str(runner), "inspect-mesh", str(mesh), *options],
        capture_output=True, encoding="ascii", timeout=30, check=False,
    )


def verify(runner, data):
    for filename, surface, volume in (
        ("unit_tetrahedron.msh", 7, 42),
        ("unit_tetrahedron41.msh", 101, 11),
    ):
        result = inspect(runner, data / filename, "--min-mean-ratio", "0.8")
        check(result.returncode == 0 and not result.stderr, result.stderr)
        lines = result.stdout.splitlines()
        check(lines[0] == "TOXAL_MESH 1", result.stdout)
        values = dict(line.split(maxsplit=1) for line in lines[1:] if not line.startswith("group "))
        check(values["nodes"] == "4" and values["tetrahedra"] == "1", values)
        check(values["exterior_faces"] == "4" and values["worst_tetrahedron"] == "0", values)
        check(values["bounds_min"] == "0 0 0" and values["bounds_max"] == "1 1 1", values)
        check(math.isclose(float(values["volume"]), 1 / 6), values)
        check(math.isclose(float(values["minimum_mean_ratio"]), 0.839947366596582), values)
        check(math.isclose(float(values["minimum_dihedral_degrees"]), 54.735610317245346), values)
        groups = [line.split()[1:] for line in lines[1:] if line.startswith("group ")]
        check(groups == [
            ["2", "0", "3", "-"],
            ["2", str(surface), "1", b"fixed-temperature".hex()],
            ["3", str(volume), "1", b"solid".hex()],
        ], groups)
        failure = inspect(runner, data / filename, "--min-mean-ratio", "0.9")
        check(failure.returncode == 1 and not failure.stdout
              and "quality gate failed" in failure.stderr, failure)

    with tempfile.TemporaryDirectory(prefix="toxal-mesh-") as folder:
        root = Path(folder)
        good = (data / "unit_tetrahedron.msh").read_bytes()
        for name, text, diagnostic in (
            ("binary.msh", good.replace(b"2.2 0 8", b"2.2 1 8"), "Only ASCII"),
            ("broken.msh", good.replace(b"200 4 2 42 1 10 30 50 90",
                                        b"200 4 2 42 1 10 30 50 91"), "undefined node"),
        ):
            path = root / name
            path.write_bytes(text)
            failure = inspect(runner, path)
            check(failure.returncode == 1 and not failure.stdout
                  and diagnostic in failure.stderr, failure)

        named = root / "named mesh.msh"
        name = "hot side μ".encode()
        named.write_bytes(good.replace(b"fixed-temperature", name))
        result = inspect(runner, named)
        check(result.returncode == 0 and f"group 2 7 1 {name.hex()}\n" in result.stdout, result)
        oversized = root / "too-big.msh"
        with oversized.open("wb") as handle:
            handle.truncate(16 * 1024 * 1024 + 1)
        failure = inspect(runner, oversized)
        check(failure.returncode == 1 and not failure.stdout and "16 MiB" in failure.stderr, failure)
        bad_option = inspect(runner, named, "--min-mean-ratio", "NaN")
        check(bad_option.returncode == 1 and not bad_option.stdout
              and "Minimum mean ratio" in bad_option.stderr, bad_option)
    print("Mesh inspection metadata, byte-exact names, quality fence and invalid inputs passed.")


if __name__ == "__main__":
    verify(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
