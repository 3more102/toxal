# Scheduled prescribed heat flux in 3D

A fixed or adaptive 3D finite-volume heat problem can now modulate its
prescribed outward wall flux independently of volumetric generation:

```cpp
problem.source_schedule = {{0., 1.}, {.020, 0.}};
problem.outward_flux_schedule = {{0., 0.}, {.012, 2.}, {.018, 0.}};
```

Each schedule starts at zero and uses strictly increasing times before the end
of the run. The nonnegative finite scale is shared by prescribed-flux walls
unless overridden. To control the x-max wall independently, set
`problem.face_outward_flux_schedule[1] = {{0., 1.}, {.014, 0.}};`.
The slots are x-min, x-max, y-min, y-max, z-min, z-max; an empty slot
inherits the shared schedule, and an empty shared schedule means scale one.
An override replaces rather than multiplies the shared schedule, and is valid
only on a prescribed outward-flux wall. Fixed temperature and convection
are unchanged. Negative outward flux adds thermal energy.
Wall callback values are sampled once at the spatial boundary face centers.
Rebuild C++ clients after the problem layout changes.

For each step, the signed net prescribed power of a boundary cell is integrated
with the interval mean of the corresponding face or shared schedule. Then the solver computes
`(M/dt + theta*K) deltaT = mean_volume_power - mean_prescribed_wall_power
- temperature_dependent_outward_power(T_old)`. The ledger counts the prescribed
part once and weights the temperature-dependent part with the selected theta
rule. Fixed steps integrate net flux energy across switches but do not resolve
temperatures at the intermediate switch time. Adaptive steps stop at the first
upcoming event in the load schedules, using constant one-sided loads during both
fine substeps. The matrix and reuse policy do not change. Unscaled walls
retain the preexisting flux arithmetic.

## Independent witness

Build using the Release core and run:

```sh
c++ -std=c++20 -O3 -Iinclude verification/experiments/verify_fvm_wall_heat_3d.cpp \
    build/libtoxal_core.a -o build/verify_fvm_wall_heat_3d
./build/verify_fvm_wall_heat_3d 96
```

The unit cube has a unit volumetric heat capacity and conductivity. The
opposing x faces have reference fluxes −4 and +2 W/m²; the other faces are
insulated. Independent binary-rational overlap durations are recorded in the
witness. An analytic discrete cosine expansion gives the field, including
both nonuniform wall-driven modes and the spatial mean. The eight-step
reference generation is 0.59765625 J, outward flux is −0.28125 J, and stored
energy is 0.87890625 J. This is a discrete Crank–Nicolson verification, not
a continuum error estimate. Two-cell fixed/adaptive and mixed-convection
tests also exercise signs, corners and schedule boundaries. Pass
`--independent` after the mesh dimension to run the reference with an
independent x-max override. Its net outward energy is −0.265625 J and
stored energy is 0.86328125 J over the same eight steps; both analytic
tests are registered in CTest.

## Runnable heating and cooling example

The built-in slab tutorial is separate from the analytic witness above. The
binary can emit comma-separated output for a spreadsheet or plotting tool:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_EXAMPLES=ON
cmake --build build --config Release --target toxal_fvm_heat_pulses_3d
./build/toxal_fvm_heat_pulses_3d adaptive ledger > heat-ledger.csv
./build/toxal_fvm_heat_pulses_3d adaptive profile > final-temperature.csv
```

Use `fixed` instead for four one-second steps. The adaptive solver lands at
every switch, and lists each accepted half step separately. The example uses
an 80 × 40 × 40 mm slab with 128 cells (128 temperature unknowns), heating at
the left wall between 0.25 and 1.75 s, internal heating from 1.25 to 2.5 s,
and convection on the right. The profile lists the final temperature at the
eight x-cell centers along a line through the slab. All columns use SI units;
net outward energy is negative when heating is dominant. Fixed and adaptive
runs have different time grids; their temperature fields need not match each
other exactly. For a multi-config generator, the executable is under its
configuration directory. With examples enabled, SDK installation also
installs this example executable.
