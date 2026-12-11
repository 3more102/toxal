# Scheduled 3D volumetric heat

Fixed and adaptive thermal finite-volume runs can multiply a spatial source
density by a piecewise-constant time schedule. Supply `source_schedule` as
`{start_s, scale}` pairs. The first segment starts at zero; every other
start is strictly increasing and before the run's end. Scales are finite
and nonnegative; the source density itself may be signed. The last scale
persists through the run end. An empty schedule is identical to the
constant-source API. Rebuild C++ clients after the problem layout changes.

For example, a pulse 10 ms on, 15 ms off, then 5 ms on at twice the power:

```cpp
problem.source_schedule = {{0., 1.}, {.010, 0.}, {.025, 2.}, {.030, 0.}};
```

Fixed steps integrate source energy from the interval average even when a
pulse switch is inside a step. This does not resolve the instantaneous
temperature at the switch; align the fixed grid or use adaptive stepping
for temporal accuracy at the transitions. Adaptive attempts land on every
switch and both half steps use the same one-sided source value. A short
interval can land on a switch below the usual minimum step; a rejected
short interval terminates rather than evading the minimum. Rejected
attempts never are counted in the accepted field or energy. The material
coefficients, spatial source shape and wall conditions remain stationary.
Changing the source scale does not invalidate the spatial matrix,
factorization or exact-duration cache.

## Independent calculation and scale witness

```sh
c++ -std=c++20 -O3 -DNDEBUG -Iinclude \
    verification/experiments/verify_fvm_pulse_heat_3d.cpp \
    build/libtoxal_core.a -o verify-pulse
for n in 32 64 96; do ./verify-pulse "$n"; done
```

The unit cube has insulating walls, constant volumetric heat capacity and
a mean-plus-cosine heat-source profile. An independent overlap integral
tracks the two pulses, and the discrete Neumann cosine eigenvalue gives
the Crank–Nicolson endpoint. The columns are n, cell count, accepted steps,
API seconds, CG iterations, source energy (J), maximum temperature error
against the time-discrete reference (K), max global/local energy defect (J),
and max source-energy error (J). The heat input is analytically 1.08 J.
Timing is one Linux core, not an endurance test. The regression suite also
checks heterogeneous insulated storage on a graded axis, no-schedule
equivalence, minimum/attempt behavior, an adaptive mode crossing several
source events, and invalid schedules.

For 884,736 cells, the eight-step run recorded 1.08 J, an error of
2.84e-13 K against the discrete reference, global and local defects of
4.67e-15 and 5.38e-17 J, and max step source-energy error 5.55e-17 J.
Observed API time was 14.294 s and peak RSS 289,912 KiB on a Xeon 8573C
with GCC 14.2. The 64³ no-schedule reference retained exactly the same
temperature and energy-ledger fingerprint across two alternating pairs.
No speed gain is claimed. A left-endpoint-only source mutant failed the
fixed-step pulse regression as intended.
