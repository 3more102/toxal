# Phase profile of genuinely time-dependent thermal materials

Use the same analytic mixed-face case as the adaptive space/time tensor test,
with conductivity, capacity, and film coefficient all genuinely varying with
time. In profile mode, call the native single-run transient entry point for
six consecutive fixed Crank–Nicolson steps of width 0.25 seconds. This matches
the physical endpoints of the three adaptive accepted pairs; it intentionally
does not time discarded full trials, adaptive controller work, or material
and cache lifetime across adaptive trial calls.

The existing `on_step_timings` callback measures six non-overlapping stages
of each accepted step: endpoint loads, material, operator, RHS,
linear solve, and diagnostics. Initial setup, initial endpoint assembly,
verification callbacks, and other unclassified work do not belong to these
six stage sums. Solver elapsed time includes those costs but excludes
external mesh and problem creation. Ratios to sums and to elapsed time are
not interchangeable. No kernel optimization is applied in this checkpoint.

Fresh Linux processes, GCC 14.2 Release, Xeon Platinum 8573C, CPU 8 pinned,
1 GiB virtual cap. Alternate 196,608 and 663,552 tetrahedra within each of three
rounds; do not execute compilation/tests during measured runs. Each profile
run requires six ordered timing records, independently checks nodal field
error and analytic heat storage and flux terms, and reports repeatable
numerical rows separately from timings.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_TESTS=ON
cmake --build build --target toxal_adaptive_space_time_tensor
ctest --test-dir build -R '^toxal_transient_space_time_tensor_phase_profile$' --output-on-failure
(ulimit -v 1048576; taskset -c 8 ./build/toxal_adaptive_space_time_tensor 48 full fixed-profile)
```

Select an available CPU instead of 8. Standard output is the numerical
witness; standard error contains six `stage` CSV rows followed by elapsed
seconds and, on Linux, peak process RSS in KiB.

## Measured result

All six runs completed. Numerical CSVs repeated byte-for-byte within each
grid. The 196,608-tetrahedron adaptive control also retained exactly its
prior published numerical rows (SHA-256
`c92088892682ee6f9bd49288854e4fa554ca99b6f86367fc61a27f99518c237c`).

| Tetrahedra | Free DOF | Median elapsed s | Median peak RSS KiB | Median material stage total s | Median linear-solve stage total s | Median material share of elapsed |
|---:|---:|---:|---:|---:|---:|---:|
| 196,608 | 34,848 | 2.5500 | 74,872 | 0.9065 | 1.2160 | 34.9% |
| 663,552 | 115,248 | 11.0501 | 235,396 | 3.2479 | 6.0264 | 29.5% |

The material stage is substantial but not the largest timed stage. On the
larger grid, linear solve took about 55% of solver elapsed; the material
stage represented about 33.1% of the sum of measured stage times. The
two ratios have different denominators. The independent field and energy
witness on 663,552 tetrahedra recorded worst errors of 5.56e-12 K and
4.10e-12 J, respectively, and numerical balance at most 5.18e-12 J.
Separate CSVs retain all timings, run-level process peaks, and the largest
numerical witness. For the next optimization, profile the existing nested
CG timings before selecting an intervention; the measurements do not show
which CG subphase is limiting. Neither Windows nor endurance was measured.
