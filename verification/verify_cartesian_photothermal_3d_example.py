"""Independent optical transfer-matrix and 1D heat oracles for the CSV tutorial."""

import cmath
import csv
import math
import subprocess
import sys


def require(ok, reason):
    if not ok:
        raise AssertionError(reason)


def read_output(exe, mode, light):
    output = subprocess.check_output([exe, mode, light], text=True)
    return [{k: float(v) for k, v in row.items()}
            for row in csv.DictReader(output.splitlines())]


def optical_stack_absorptance():
    """Continuum two-layer transfer matrix, independent of the C++ FEM."""
    a, b, c, d = 1, 0, 0, 1
    for n in (1.7, 2.25 + .18j):
        delta = 2 * math.pi * n / 3
        co, si = cmath.cos(delta), -1j * cmath.sin(delta)
        a, b, c, d = (a*co + b*n*si, a*si/n + b*co,
                      c*co + d*n*si, c*si/n + d*co)
    exit_index = 1.35
    t = 2 / (a + exit_index*b + c + exit_index*d)
    r = t * (a + exit_index*b) - 1
    return 1 - abs(r)**2 - exit_index*abs(t)**2


def be_profile(width, heat, pulse_durations, step):
    """Solve reduced 1D implicit heat equations using a tridiagonal sweep."""
    dof = len(width)
    current = [300.] * dof
    edges = [0.] + [3.4/(x+y) for x, y in zip(width, width[1:])] + [0.]
    storage = [1.6e6*w/step for w in width]
    for active_s in pulse_durations:
        diag = [storage[i] + edges[i] + edges[i+1] for i in range(dof)]
        rhs = [storage[i]*current[i] + active_s/step*heat[i]*width[i]
               for i in range(dof)]
        for i in range(1, dof):
            factor = -edges[i]/diag[i-1]
            diag[i] += factor*edges[i]
            rhs[i] -= factor*rhs[i-1]
        current[-1] = rhs[-1]/diag[-1]
        for i in range(dof-2, -1, -1):
            current[i] = (rhs[i] + edges[i+1]*current[i+1])/diag[i]
    return current


def main(exe):
    ledger = read_output(exe, "ledger", "lit")
    profile = read_output(exe, "profile", "lit")
    require(len(ledger) == 8 and len(profile) == 17, "wrong CSV dimensions")
    length = 2**-20
    area = 6*length**2
    step = .5e-9
    durations = [0., step, step, step, .25e-9, 0., 0., 0.]
    require(profile[0]["z_left_m"] == 0 and profile[-1]["z_right_m"] == length,
            "wrong optical extent")
    for left, right in zip(profile, profile[1:]):
        require(left["z_right_m"] == right["z_left_m"], "noncontiguous grid")
    widths = [x["z_right_m"]-x["z_left_m"] for x in profile]
    heat = [x["illuminated_source_W_m3"] for x in profile]
    require(min(widths) > 0 and min(heat) == 0 and max(heat) > 0,
            "invalid grid or heat localization")
    power = area*math.fsum(w*q for w, q in zip(widths, heat))
    reference = 5e8*area*optical_stack_absorptance()
    require(abs(power-reference)/reference < 2e-4, "optical power does not match layer matrix")
    expected_heat = [power*t for t in durations]
    for i, (row, energy) in enumerate(zip(ledger, expected_heat), start=1):
        require(abs(row["time_s"]-step*i) < 1e-23, "wrong thermal time")
        require(abs(row["source_J"]-energy) < 2e-24, "pulse energy mismatch")
        require(abs(row["stored_J"]-energy) < 3e-22, "temperature energy mismatch")
        require(row["outward_J"] == 0, "unexpected outward flux")
        require(abs(row["balance_defect_J"]) < 3e-22, "reported energy defect")
    expected_t = be_profile(widths, heat, durations, step)
    max_error = max(abs(r["final_temperature_K"]-t) for r, t in zip(profile, expected_t))
    require(max_error < 2e-9, "temperature mismatch against the independent heat solve")
    require(max(expected_t)-min(expected_t) > .02, "fixture lacks a thermal gradient")

    dark = read_output(exe, "ledger", "dark")
    dark_profile = read_output(exe, "profile", "dark")
    require(len(dark) == 8 and len(dark_profile) == 17, "dark run incomplete")
    require(all(r["source_J"] == 0 and abs(r["stored_J"]) < 3e-22 for r in dark),
            "dark run acquired energy")
    require(all(r["illuminated_source_W_m3"] == 0 and
                abs(r["final_temperature_K"]-300.) < 2e-9 for r in dark_profile),
            "dark cell fields changed")
    rejected = subprocess.run([exe, "invalid"], capture_output=True, text=True)
    require(rejected.returncode == 2 and not rejected.stdout, "invalid arguments not rejected")
    print(f"absorbed_W={power:.12g} stack_W={reference:.12g} "
          f"total_injected_J={math.fsum(expected_heat):.12g} max_temperature_error_K={max_error:.12g} "
          f"temperature_range_K=[{min(expected_t):.12g},{max(expected_t):.12g}]")


if __name__ == "__main__":
    main(sys.argv[1])
