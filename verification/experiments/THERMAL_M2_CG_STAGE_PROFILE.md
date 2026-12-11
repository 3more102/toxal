# Solver-stage comparison for a genuinely varying thermal tensor

This experiment uses the independently manufactured mixed-boundary fixture
described in [the transient-phase profile](THERMAL_M2_TRANSIENT_PHASE_PROFILE.md).
Each solve advances six fixed 0.25 s Crank–Nicolson steps. Only the
preconditioner changes: no preconditioner (the default), explicit Jacobi, or
natural-order IC(0). The material, quadrature, mesh, physical endpoints,
absolute CG tolerance (1e-14), relative CG tolerance (1e-13), manufactured
reference, and energy checks are the same. Different CG paths may round
differently; cross-mode equivalence means meeting the same analytic and
residual tolerances, not equal floating-point bytes.

Compile in Release and run each case in a fresh process. Example for Linux
with a 1 GiB virtual address-space limit and an available CPU numbered 8:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_TESTS=ON
cmake --build build --target toxal_adaptive_space_time_tensor
ctest --test-dir build -R 'toxal_transient_space_time_tensor_(phase_profile|cg_)' --output-on-failure
for pc in none jacobi ic0; do
  (ulimit -v 1048576; taskset -c 8 ./build/toxal_adaptive_space_time_tensor 48 full fixed-profile "$pc")
done
```

Standard output contains only the numerical witness. Standard error contains
the existing per-stage timing records, one nested CG record per step and a
final total elapsed, plus Linux peak RSS. The CG record fields are step,
preconditioner, iteration count, initial residual, certified residual,
setup/matvec/preconditioner-application seconds, matvec/application/factor
counts, then count and seconds for each of initial/direction/certification
matvecs. Setup includes cache matching and factor construction when needed.
The difference between the enclosing solve phase and the three nested totals
is not attributed to one specific operation; it can include vector work,
validation, bookkeeping, and instrumentation. RSS is process-wide, not
memory allocated by CG alone.

The automated tests also require nonnegative finite timing samples, sum
agreement of the three matvec counts, a direction and true-residual
evaluation, preconditioner use when configured, one IC(0) factor per changing
operator, and the certified stopping threshold. No production solver code or
default is changed. This fixed-step experiment is neither an adaptive timing
comparison nor an endurance or cross-platform result.

## Measured results

Eighteen independent Linux Release processes on an Intel Xeon Platinum 8370C,
GCC 14.2.0, pinned to CPU 8 with a 1 GiB virtual limit. Three rounds rotated
the order of the preconditioners. No local build or tests ran concurrently
with the measured solves. The shared host was not reserved. Reported solve
elapsed excludes mesh generation and the final reporting; the six-step
linear stage and nested quantities are summed within each run before taking
their medians.

| Tetrahedra | Free DOF | CG method | Median elapsed s [min, max] | Peak RSS median KiB | Total iterations | Linear stage median s |
|---:|---:|:---|---:|---:|---:|---:|
| 196,608 | 34,848 | None | 3.022 [2.992, 3.149] | 74,884 | 2,101 | 1.550 |
| 196,608 | 34,848 | Jacobi | 2.815 [2.766, 2.830] | 74,752 | 1,739 | 1.338 |
| 196,608 | 34,848 | IC(0) | 2.413 [2.303, 2.455] | 82,816 | 542 | 0.895 |
| 663,552 | 115,248 | None | 15.062 [13.980, 21.695] | 247,824 | 3,050 | 9.488 |
| 663,552 | 115,248 | Jacobi | 13.924 [13.192, 24.362] | 235,408 | 2,555 | 8.406 |
| 663,552 | 115,248 | IC(0) | 10.786 [10.489, 11.444] | 273,000 | 795 | 5.399 |

On the larger grid the IC(0) median elapsed was 28.4% lower than the
unpreconditioned median, with approximately 10.2% more peak RSS and 73.9%
fewer CG iterations. IC(0) was faster in every round on both grids. The
unpreconditioned matvec median was 6.995 s on the larger grid, of which
6.938 s was the direction matvec. Under IC(0) those aggregate matvecs took
2.335 s, setup took 0.209 s, and preconditioner applications took 2.131 s;
the factor was rebuilt at each of the six different operators. Jacobi was
slower than the unpreconditioned method in one of the large rounds despite
fewer iterations; do not infer a general wall-time gain.

All samples passed the independent temperature and energy checks. Across
all solvers and sizes, worst temperature error was 5.56e-12 K, worst
independent energy error was 4.10e-12 J, and worst absolute balance was
5.27e-12 J. All certified residuals met the prescribed stopping rule. The
numerical CSV repeated byte for byte within each size and method across all
three repetitions; the large unpreconditioned and existing adaptive control
also matched the v153 fingerprints exactly. No performance comparisons are
made across the two hardware models. See the [run CSV](../../docs/verification/thermal-m2-cg-stage-profile/run-results.csv)
and [step CSV](../../docs/verification/thermal-m2-cg-stage-profile/step-results.csv).

This identifies direction matvec and the IC(0) apply as specific follow-up
targets, not sufficient reason to change the default: memory trade-offs,
larger scaling, adaptive trials and ill-conditioned or other boundary
conditions are not covered. Linux regression: 662 unit tests and 117 CTest
groups passed. No new Windows, endurance or vendor timing claim.
