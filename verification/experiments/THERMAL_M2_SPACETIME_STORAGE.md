# Conservative heat storage with space–time capacity

This manufactured test isolates prescribed volumetric capacity, not nonlinear
temperature-dependent materials. On a unit cube with insulated faces and
constant conductivity, take

```text
T(t)     = 2 + t
C(x,y,t) = 1 + x + t(1+y)/4
q(x,y,t) = d(C T)/dt = 1 + x + (1+y)(2+2t)/4
H(t)     = integral(C T dV) = (1.5 + 0.375t)(2+t).
```

There is no conduction flux in the exact field. Crank–Nicolson integrates the
affine-in-time source exactly on any step. Constant-in-space temperature means
the weak storage term `C T phi_i` is degree two in space; this is not a
claim that degree-two quadrature integrates every entry of the general
space-dependent mass matrix exactly.

The executable checks every published field, the integrated heat content,
source energy and balance to an absolute tolerance of 2e-8 in their respective
units. It tests both equal fixed steps and unequal accepted adaptive steps.
The negative control substitutes the spatial mean of capacity while keeping
the actual source. Total heat content and balance still close, but the
temperature oracle must detect an error greater than 0.01 K. This distinguishes
conservation from spatial correctness without injecting an energy deficit.

```sh
cmake --build build --target toxal_spacetime_storage
ctest --test-dir build -R '^toxal_spacetime_storage$' --output-on-failure
./build/toxal_spacetime_storage larger
```

## Measured Linux verification

GCC 14.2.0 Release on a Xeon Platinum 8370C, CPU affinity 0–7, with
a 1 GiB process virtual-memory cap. Two invocations at each of 3,072,
24,576, and 196,608 tetrahedra; 729, 4,913, and 35,937 free DOFs,
respectively. All recorded numerical diagnostics matched across repeats.
Every fixed run and adaptive run accepted four steps; no rejections were
expected for the exact-model CN case.

At 196,608 tetrahedra, the maximum fixed/adaptive field errors were
2.24e-12 / 8.51e-12 K. The spatial-mean control had 0.3059 K maximum
field error while its balance residual remained below 1.12e-13 J. All
three paths together took 7.95–12.37 s with process peak RSS below 90 MiB.
Timing variability is recorded, not used to claim a speedup. Source-energy
error was zero at printed precision; maximum heat-content error was below
3.11e-13 J. Raw results and RSS are in
[the evidence directory](../../docs/verification/thermal-spacetime-storage/).

The fresh Release check passed 662 unit cases and 128 CTest groups on Linux.
No Windows, vendor benchmark, or long-duration result is implied. No
production defaults or solver kernels changed.


## Quadratic capacity: exact action on a constant temperature

The additional mode keeps the cube insulated and prescribes

```text
T(t)     = 2 + t
C(x,y,t) = 1 + x² + t(1+y²)/4
q(x,y,t) = 1 + x² + (1+y²)(2+2t)/4
H(t)     = ((4+t)/3)(2+t).
```

The temperature has no gradient, and the weak storage integrand
`C T phi_i` is cubic. The positive degree-three rule integrates this
action exactly, even though a generic mass entry `C phi_i phi_j` is
quartic and is **not** guaranteed exact. The source uses degree-three
quadrature in all three paths, so the fixed-step comparison changes only
the capacity rule. Because `q` is affine in time, CN source integration
adds no analytical time-discretization error in this fixture. The four-point
negative control must retain independent agreement on global energy yet
have a local field error over 100 times larger than the corrected result.

```sh
ctest --test-dir build -R '^toxal_spacetime_storage(_quadratic)?$' --output-on-failure
for size in compact medium larger; do
    (ulimit -v 1048576; taskset -c 0-7 ./build/toxal_spacetime_storage quadratic "$size")
done
```

On Linux GCC 14.2.0 Release (Xeon Platinum 8573C, CPU affinity 0–7,
1 GiB process virtual-memory cap), this mode was run twice at each of the
three mesh sizes above. All numerical metrics matched across repetitions.
Each path accepted four steps and the adaptive case rejected none. On
196,608 tetrahedra the default fixed-step field error was 5.16e-8 K
against 3.65e-12 K with the degree-three rule (the adaptive degree-three
case was 8.69e-12 K). Both fixed paths had a balance residual of 8.99e-14 J:
checking energy alone would not distinguish the rules. The maximum absolute
heat-content error for those three large-mesh paths was 3.24e-13 J.

The whole three-path large-mesh invocation took 4.96–5.38 s and used
91,300–91,428 KiB peak RSS. The two fixed-path timings overlap; these
measurements are not evidence of a performance improvement. See the
[raw measurements](../../docs/verification/thermal-quadratic-spacetime-storage/).
The production solver, defaults, and native checkpoint format did not change.
This does not verify arbitrary quadratic mass matrices, nonlinear capacity,
Windows, vendor equivalence, or sustained runtime.

The Linux Release regression passed 662 unit cases and 131 CTest groups.

## Temporal convergence with a known nonzero error

Set `C=(1+x²)A(t)`, with `A(t)=1+t²/4`, in the same insulated cube.
Then `q=(1+x²)(1+t+3t²/4)` gives the exact temperature `T(t)=2+t`.
The degree-three rules integrate both weak forms for a spatially uniform
field. Unlike the earlier case, the source is quadratic in time, so the
CN trapezoid introduces a nonzero, analytically predictable error.
For a uniform step `dt`, the time quadrature exceeds the exact time
integral by `dt³/8` per step after removing the spatial factor. Thus the
discrete temperature is `T_CN(t)=T(t)+t*dt²/(8 A(t))`. The predicted
final temperature error is `dt²/10`. The integrated energy excess at
an endpoint is `t*dt²/6`, obtained independently from the spatial
integral of `1+x²`. Conservation must hold against the discrete source,
not be used as evidence that the physical trajectory is exact.

The witness checks every accepted frame and ledger against these formulas.
Halving the step twice must reduce final error by a factor of four each
time. Run the compact CTest or the same witness at larger scale:

```sh
ctest --test-dir build -R '^toxal_spacetime_storage_temporal$' --output-on-failure
(ulimit -v 1048576; taskset -c 0-7 ./build/toxal_spacetime_storage temporal larger)
```

Two fresh invocations per mesh matched in all numerical columns. On
196,608 tetrahedra (35,937 free DOFs), the physical endpoint errors
were 0.006250000001, 0.001562500005 and 0.000390625005 K at
4, 8 and 16 steps. Agreement with the predicted discrete field was
within 8.48e-12 K on that mesh. Maximum discrete storage error was
3.22e-13 J and the absolute balance residual was at most 1.04e-13 J.
The three-case invocation took 5.63–5.88 s with process peak RSS at
most 57,740 KiB under 1 GiB VA (Linux GCC 14.2.0 Release, AMD EPYC
9V74, CPU affinity 0–7). This is a correctness result, not an optimization.
[Measurements](../../docs/verification/thermal-temporal-storage/) record
both meshes and repeats. Full Linux Release regression passed 662 unit
cases and 132 CTest groups. Production code and defaults are unchanged.

## Independent check of adaptive accept/reject decisions

Use the same quadratic-in-time source. For an attempted macro-step
`dt` at end time `t`, the full trapezoid adds `dt³/8` to the scalar
storage above the physical answer; the two half-steps add `dt³/32`.
The difference is thus `3 dt³ / (32 A(t))` in temperature. Dividing by
the CN Richardson factor and absolute-only tolerance predicts the
adaptive solver's normalized estimator on **every** attempt, even with
previous accumulated error (which cancels between the trial paths).
Reconstruct the accepted trajectory by adding `dt³/32` only for accepted
attempts; the physical integrated energy excess on each accepted interval
is `dt³/24`. Compare callback extrema with the analytic spatially uniform
field, verify both half-steps converged, and compare every ledger with its
matching accepted time. This catches advancing the clock on rejection,
applying extrapolation instead of the refined field, or accumulating the
rejected trial's heat input.

```sh
ctest --test-dir build -R '^toxal_spacetime_storage_temporal_adaptive$' --output-on-failure
(ulimit -v 1048576; taskset -c 0-7 ./build/toxal_spacetime_storage temporal-adaptive larger)
```

Both repeats gave identical numerical outputs at 3,072 and 196,608
tetrahedra. On the larger mesh (35,937 free DOFs), tightening the
absolute local tolerance from 2e-4 K to 2e-5 K changed the physical
endpoint error from 6.99006e-4 K to 1.52172e-4 K, a 4.59× improvement.
The solver accepted 6 and 13 steps and rejected 1 and 2, respectively.
All trial accept/reject decisions matched the independent oracle; the
maximum absolute difference in the dimensionless estimator was 5.12e-10.
The largest discrepancy from the discrete temperature oracle was
2.34e-11 K. Discrete energy balance was within 7.78e-14 J. The **global**
physical error exceeds the **local** tolerance at both settings.

The two-tolerance large-mesh invocation took 14.49–15.53 s with process
peak RSS at most 94,808 KiB under 1 GiB VA (Linux GCC 14.2 Release,
AMD EPYC 9V74, affinity 0–7). See the
[recorded measurements](../../docs/verification/thermal-temporal-adaptive-storage/).
The Linux Release suite passed 662 unit cases and 133 CTest groups.
No production defaults, algorithms, or checkpoint formats changed.

## Rounded absolute-time midpoint with dynamic capacity

Apply the manufactured solution in local time `u = t - origin`
on 0–15 s. Three accepted five-second macro-steps use half-widths
2.5/2.5 at origin zero. With origin 2^52 s, the unit clock bin
forces half-width pairs 2/3, 3/2 and 2/3 s. This is a deliberately
synthetic floating-point stress case, not a claim about physical run duration.
With half-widths `l,r`, the independent temperature defect in the
accepted step is `(l³+r³)/(8A(u))`, and the corrected Richardson
estimate is that same local defect divided by the absolute tolerance.
The reference does not treat rounded halves as equal.

Two repeats on 3,072 and 196,608 tetrahedra matched in all numerical
columns. At 196,608 tetrahedra and 35,937 free DOFs, the ordinary and
rounded endpoints were 17.204694323142 K and 17.229257641921 K
(a 0.0245633 K difference). The largest error from the respective
discrete field reference was 3.60e-12 K. The largest absolute source
ledger error was 1.14e-13 J, and the energy balance residual was no more
than 1.28e-11 J. A closed global energy ledger would not distinguish
the two different time grids. The paired invocation took 5.13–5.36 s,
with at most 95,272 KiB peak RSS under 1 GiB VA (Linux Release, GCC
14.2, AMD EPYC 9V74, CPU affinity 0–7).
[Measurements](../../docs/verification/thermal-temporal-rounded-storage/)
record both grids and repeats. All 662 unit cases and 134 CTest groups
passed. Production defaults and kernel behavior are unchanged.

```sh
ctest --test-dir build -R '^toxal_spacetime_storage_temporal_rounded$' --output-on-failure
(ulimit -v 1048576; taskset -c 0-7 ./build/toxal_spacetime_storage temporal-rounded larger)
```
