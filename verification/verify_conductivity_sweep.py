"""Verify real toxal-run batch output against an analytic convection wall."""
import argparse
import csv
import io
import json
import subprocess
from pathlib import Path
import tempfile

from verify_thermal_project import invoke, near, require, solve


def run(runner, fixture, output=None, evidence=None):
    original = fixture.read_bytes()
    conductivity = [4, 0.25, 1, 2, 8, 16, 32, 0.5]
    raw = invoke(runner, "sweep-conductivity", fixture, *conductivity)
    require(raw == invoke(runner, "sweep-conductivity", fixture, *conductivity),
            "Independently repeated sweep emitted different CSV.")
    reader = csv.DictReader(io.StringIO(raw))
    fields = ["conductivity_W_m_K", "min_K", "max_K", "generated_W", "neumann_out_W",
              "convection_out_W", "fixed_out_W", "balance_defect_W", "max_free_residual_W", "iterations"]
    require(reader.fieldnames == fields, "Unexpected conductivity CSV columns.")
    rows = list(reader)
    require([float(row["conductivity_W_m_K"]) for row in rows] == conductivity, "Sweep order or coverage changed.")
    examples = []
    with tempfile.TemporaryDirectory(prefix="toxal-sweep-check-") as temp:
        work = Path(temp)
        for index, (k, case) in enumerate(zip(conductivity, rows, strict=True)):
            result = {name: float(value) for name, value in case.items()}
            rate = 0.25 * (400 - 300) / (0.5 / k + 1 / 12)
            cold = 300 + rate / (0.25 * 12)
            near(result["min_K"], cold, 2e-8, "Minimum wall temperature")
            near(result["max_K"], 400, 2e-8, "Maximum wall temperature")
            near(result["convection_out_W"], rate, 2e-8, "Analytic convective power")
            near(result["fixed_out_W"], -rate, 2e-8, "Analytic fixed-face power")
            near(result["balance_defect_W"], 0, 2e-8, "Energy balance")
            near(result["max_free_residual_W"], 0, 2e-8, "Free residual")
            project = work / f"case-{index}.toxal"
            project.write_bytes(original.replace(b"material homogeneous isotropic 2\n",
                                                 f"material homogeneous isotropic {k}\n".encode("ascii")))
            direct, _ = solve(runner, project, work / f"case-{index}.vtk")
            for name in fields[1:]:
                require(result[name] == direct[name], f"{name} differs from standalone solve at K={k}")
            examples.append(dict(k_W_m_K=k, analytical_cold_K=cold,
                                 simulated_cold_K=result["min_K"], analytical_outward_W=rate,
                                 simulated_outward_W=result["convection_out_W"]))
        anisotropic = work / "tensor.toxal"
        anisotropic.write_bytes(original.replace(b"TOXAL_PROJECT 1", b"TOXAL_PROJECT 2")
                                          .replace(b"isotropic 2\n", b"anisotropic 2 2 2 0 0 0\n"))
        abort = work / "one-iteration.toxal"
        abort.write_bytes(original.replace(b"jacobi 2000 1e-13 1e-14", b"jacobi 1 1e-13 1e-10")
                          .replace(b"xmin temperature 400", b"xmin temperature 310")
                          .replace(b"xmax convection 12 300", b"xmax temperature 300"))
        # The tiny K case has a small right-hand side, and a loose absolute
        # tolerance intentionally accepts its initial guess. The ordinary K
        # case cannot converge in one iteration. No rows should escape.
        low_k = work / "low-k.toxal"
        low_k.write_bytes(abort.read_bytes().replace(b"isotropic 2\n", b"isotropic 1e-12\n"))
        invoke(runner, "solve", low_k)
        invoke(runner, "solve", abort, success=False)
        invalid = [
            (fixture, (), "between 1 and 32"),
            (fixture, (0,), "positive"),
            (fixture, (-1,), "positive"),
            (fixture, ("nan",), "finite"),
            (fixture, ("inf",), "finite"),
            (fixture, ("2suffix",), "positive"),
            (fixture, ("2", "2.0"), "Duplicate"),
            (fixture, tuple(range(1, 34)), "between 1 and 32"),
            (anisotropic, (2,), "isotropic"),
            (abort, ("1e-12", 2), "sample 2"),
        ]
        for project, args, reason in invalid:
            process = subprocess.run([str(runner), "sweep-conductivity", str(project), *map(str, args)],
                                     capture_output=True, text=True, timeout=90)
            require(process.returncode != 0 and not process.stdout and reason in process.stderr,
                    f"Wrong failure contract for {project.name} {args}: {process}")
    require(original == fixture.read_bytes(), "Sweep modified the project.")
    if output:
        output.write_bytes(raw.encode("ascii"))
    if evidence:
        evidence.write_text(json.dumps(examples, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(f"{len(rows)} sweep/analytic/direct comparisons; {len(invalid)} rejection controls; deterministic CSV.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    run(args.runner.resolve(), args.fixture.resolve(), args.csv, args.json)


if __name__ == "__main__":
    main()
