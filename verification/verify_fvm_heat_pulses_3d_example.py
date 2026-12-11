"""Validate the public example against an independent 1D tridiagonal model."""
import csv
import io
import math
import subprocess
import sys


def run(binary, mode, output):
    result = subprocess.run(
        [binary, mode, output], check=True, capture_output=True, text=True
    )
    return list(csv.DictReader(io.StringIO(result.stdout)))


def tridiagonal(diagonal, off, rhs):
    """Thomas elimination on the eight independent x-cell temperatures."""
    d, y = list(diagonal), list(rhs)
    for i in range(1, len(d)):
        multiplier = off / d[i - 1]
        d[i] -= multiplier * off
        y[i] -= multiplier * y[i - 1]
    y[-1] /= d[-1]
    for i in range(len(d) - 2, -1, -1):
        y[i] = (y[i] - off * y[i + 1]) / d[i]
    return y


def pulse_duration(t0, t1, start, stop):
    return max(0.0, min(t1, stop) - max(t0, start))


def near(actual, expected, tolerance):
    if not math.isfinite(actual) or abs(actual - expected) > tolerance:
        raise ValueError(f"{actual:.17g} != {expected:.17g} (+/- {tolerance:.1g})")


def check(binary, mode):
    rows = run(binary, mode, "ledger")
    profile = run(binary, mode, "profile")
    times = [float(row["time_s"]) for row in rows]
    if not times or mode == "fixed" and times != [1.0, 2.0, 3.0, 4.0]:
        raise ValueError(f"Unexpected step endpoints: {times}")
    if mode == "adaptive" and not {0.25, 1.25, 1.75, 2.5, 4.0} <= set(times):
        raise ValueError("Adaptive ledger did not land on all switch times")
    near(times[-1], 4.0, 0.0)
    area, dx, k = 0.04**2, 0.01, 20.0
    mass = 2e6 * area * dx
    inner = k * area / dx
    convection = area / (dx / (2 * k) + 1 / 50)
    diag = [inner] + [2 * inner] * 6 + [inner + convection]
    rise = [0.0] * 8
    last = volume_sum = wall_sum = 0.0
    for t, row in zip(times, rows):
        dt = t - last
        if not dt > 0.0 or int(row["linear_iterations"]) < 0:
            raise ValueError("Invalid step in ledger")
        volume = 15000.0 * area * dx * pulse_duration(last, t, 1.25, 2.5)
        wall = -800.0 * area * pulse_duration(last, t, 0.25, 1.75)
        volume_sum += 8 * volume
        wall_sum += wall
        operator_rise = [
            diag[i] * rise[i]
            - (inner * rise[i - 1] if i > 0 else 0.0)
            - (inner * rise[i + 1] if i < 7 else 0.0)
            for i in range(8)
        ]
        increment_rhs = [volume - dt * value for value in operator_rise]
        increment_rhs[0] -= wall
        delta = tridiagonal(
            [mass + 0.5 * dt * v for v in diag], -0.5 * dt * inner, increment_rhs
        )
        outward = wall + dt * convection * (rise[-1] + delta[-1] / 2)
        rise = [x + change for x, change in zip(rise, delta)]
        near(float(row["source_J"]), 8 * volume, 2e-11)
        near(float(row["outward_J"]), outward, 2e-11)
        near(float(row["stored_J"]), mass * sum(delta), 2e-10)
        near(float(row["balance_defect_J"]), 0.0, 2e-10)
        near(float(row["max_cell_defect_J"]), 0.0, 2e-10)
        last = t

    near(volume_sum, 2.4, 1e-13)
    near(wall_sum, -1.92, 1e-13)
    if len(profile) != 8:
        raise ValueError("Unexpected temperature profile length")
    error = 0.0
    for i, row in enumerate(profile):
        near(float(row["x_m"]), (i + 0.5) * dx, 1e-15)
        temp = float(row["temperature_K"])
        near(temp, 300.0 + rise[i], 5e-10)
        error = max(error, abs(temp - (300.0 + rise[i])))
    print(f"{mode}: {len(rows)} steps; maximum temperature difference {error:.6g} K")


def main(binary):
    check(binary, "fixed")
    check(binary, "adaptive")
    invalid = subprocess.run([binary, "bad-mode"], capture_output=True, text=True)
    if invalid.returncode != 2 or invalid.stdout or "Usage:" not in invalid.stderr:
        raise ValueError("Invalid command must fail without writing data")


if __name__ == "__main__":
    main(sys.argv[1])
