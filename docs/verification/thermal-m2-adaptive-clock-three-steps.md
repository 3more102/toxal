# Adaptive 3D clock grid: three consecutive accepted steps

This is a manufactured insulated box: volume 0.125 m³, uniform unit
volumetric capacity and positive conductivity (0.001), initially at 0 K
in the numerical reference. The source is the uniform ramp `q=t-origin`.
There are three 5-second macro steps. At absolute origin 2^52 seconds the
actual midpoint offsets are 2, 8, and 12 seconds, so the substep widths
alternate 2+3, 3+2, 2+3. The ordinary control uses 2.5+2.5 every time.

The independent temperature references at the three published fields are:

- Crank–Nicolson: 12.5, 50, 112.5 K (analytical ramp integral).
- Backward Euler with ordinary grid: 18.75, 62.5, 131.25 K.
- Backward Euler with rounded grid: 19, 63, 132 K.

The last two rows are independent discrete right-rectangle reference
values, not a claim that backward Euler integrates the ramp exactly.
Per-step source energy is the temperature increment times 0.125 J/K.
The witness checks every published temperature, publication order, ledger
and Richardson estimate, plus cumulative heat. It requires three accepted
steps, no rejections and six accepted substep diagnostics.

## Reproduce

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build --target toxal_core
c++ -DNDEBUG -O3 -std=c++20 -Iinclude \
  verification/experiments/verify_adaptive_clock_three_steps_3d.cpp \
  build/libtoxal_core.a -o clock-three
verification/experiments/run_adaptive_clock_three_steps.sh ./clock-three NEW_OUTPUT_DIR 8
```

Choose a CPU allowed by your Linux environment. The launcher caps each process
at 1 GiB of virtual address space, runs the matrix in sequence, and creates
its pass hash only after a byte-identical repeat of the largest rounded CN
trace. Runtime and peak memory are measured separately and not compared
byte-for-byte. If the output directory exists, it refuses to overwrite it.
This is a short multi-step validation, not an endurance test or comparison
with other software.

## Observed Linux Release results

GCC 14.2, Xeon Platinum 8573C, pinned CPU 8. Other regular tests ran on
different CPUs in the shared host. The solver measurement includes the
per-frame audit callback but excludes mesh creation. No timings are
used as a speedup claim.

- 196,608 tetrahedra / 35,937 free degrees of freedom: both integrators,
  ordinary and rounded clocks. Maximum field error 1.039e-10 K over the
  four cases and their emitted time levels.
- 1,572,864 tetrahedra / 274,625 free degrees of freedom: both integrators
  on the rounded clock. Final CN rise 112.5 K and integrated input 14.0625 J;
  BE matched its discrete 132 K and 16.5 J references. Largest field error
  6.069e-11 K and largest absolute per-step closure error 1.569e-12 J.
- Large CN first/repeat: 28.40 / 21.87 seconds, peak RSS 363,120 / 363,160
  KiB, and identical three-row SHA-256
  `8bc2fdd7a40011ac08c91a25677aaeebd3b520b68edc6b4eba59b915dc451c96`.
  Large BE: 27.27 seconds, peak RSS 358,840 KiB.
- A deliberately tighter 128 MiB virtual cap rejected the large CN case
  with `std::bad_alloc` and no diagnostic rows. The exact failing allocation
  was not identified. This is not a claim of the minimum successful cap.
- 662 unit cases and 104 CTest entries passed. No native Windows or licensed
  competitor results were measured.

[Measured frame records](thermal-m2-adaptive-clock-three-steps.csv) contain
the temperature error, energy, normalized estimator and portable field
fingerprint, including the independent large-repeat process.
