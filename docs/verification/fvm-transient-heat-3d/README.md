# Transient 3D Cartesian finite-volume heat

`toxal::fvm::solve_transient_heat_3d` advances cell-centered temperatures
on the [orthogonal steady heat geometry](../fvm-steady-heat-3d/README.md),
with stationary sources, conductivity and face boundary conditions,
and positive, possibly heterogeneous volumetric heat capacity. The
uniform cell dimensions can differ between axes. The same scalar
series-resistance law applies across material interfaces and film walls.
All prescribed-flux boundaries are allowed because storage removes the
steady operator's constant nullspace.

Backward Euler uses the new heat rate; Crank–Nicolson averages old and
new rates. For each step the code solves for a temperature increment:
`(M/dt + theta*K) deltaT = generation - outward(T_old)`.
The fixed CSR assembly and its IC(0) factor or
[3D V-cycle](../fvm-geometric-multigrid-3d/README.md) are reused
throughout one integration. The implementation overwrites the
face-rate scratch with the new endpoint and retains the old physical
outward rate per cell for the energy audit. Each shared face is
computed once per endpoint and used with opposite signs by neighbors.

Accepted step records report the signed domain and maximum cellwise
defects in joules. An optional cap rejects a step if either defect
exceeds it; that trial does not change the last accepted temperature
or the accepted ledger. Linear nonconvergence also never commits the
trial. Inputs with an unrepresentable mass contribution are rejected.
This is fixed-step, linear scalar conduction with stationary data,
not adaptive timestep, nonlinear capacity, radiation, or GPU/MPI.
Crank–Nicolson does not guarantee monotone decay when underresolved.

## Independent checks

- On an insulated 7×5×9 box with heterogeneous conductivity and heat
  capacity, generation proportional to local capacity produces the
  uniform analytical 3.5 K/s ramp for both methods. One IC(0) build
  serves all four steps and source equals storage.
- On a 13×7×9 insulated box, a product cosine is a spatially discrete
  Neumann eigenvector; its eigenvalue is
  `sum_d 4/h_d² * sin²(pi/(2*n_d))` in the unit material and box.
  Comparing to exponential decay of this discrete mode isolates
  **temporal**, not spatial, accuracy.
- A single cell convecting on the z-high wall matches the exact
  discrete cooling and endpoint wall energy. A strict energy cap
  rejects both a first step and a second trial after a nonempty
  accepted prefix (a synthetic binary64 rounding boundary).
  Additional controls exercise a one-iteration linear cap, zero heat
  capacity, unresolved diagonal mass and invalid timestep.

| Method | 8 steps max error (K) | 16 steps | 32 steps |
|:---|---:|---:|---:|
| Backward Euler | 0.01822093 | 0.00932581 | 0.00471905 |
| Crank–Nicolson | 3.503416e-4 | 8.749543e-5 | 2.186824e-5 |

The observed temporal orders are first and second respectively. The
largest global defect in this control was under 4.17e-16 J.

## Scaling and reproduction

Use a Release build on Linux:

```sh
c++ -O3 -DNDEBUG -std=c++20 -Iinclude \
  verification/experiments/verify_fvm_transient_3d_scale.cpp \
  /path/to/build/libtoxal_core.a -o /tmp/toxal-fvm-transient-3d
(ulimit -v 1048576; taskset -c 8 /tmp/toxal-fvm-transient-3d 64)
```

The scale case is eight Crank–Nicolson steps and uses the independently
known exact **time-discrete** amplification of the three-axis mode.
Its error is not the error against the continuum heat equation.
Whole API timings include setup, the one hierarchy and every
iteration and physical check; RSS is the whole-process peak.

Linux GCC 14.2 Release on a pinned Xeon Platinum 8573C logical CPU
(CPU 8), with a 1,024 MiB virtual address-space limit. All rows used
the same accuracy controls and one hierarchy per eight-step run:

| Grid | DOFs | Runs | Time (s), median | CG iterations | Peak RSS (KiB) |
|---:|---:|---:|---:|---:|---:|
| 32³ | 32,768 | 3 | 0.1960 | 120 | 13,296 |
| 48³ | 110,592 | 3 | 1.1205 | 144 | 40,476 |
| 64³ | 262,144 | 3 | 2.7555 | 160 | 93,396 |
| 96³ | 884,736 | 1 | 14.5230 | 200 | 310,632 |
| 128³ | 2,097,152 | 1 | 38.0320 | 232 | 733,500 |

The 128³ witness reached 2,097,152 degrees of freedom for eight
accepted steps. Its maximum difference from the exact time-discrete
mode was 1.71e-13 K, while the largest global and local step defects
were 2.72e-16 J and 1.31e-17 J. This is a single reference run at
this size, not an endurance or commercial-solver comparison.

```sh
(ulimit -v 1048576; taskset -c 8 /tmp/toxal-fvm-transient-3d 128)
```

Linux Release passed 586 unit cases and all 18 CTest groups. Nineteen
focused FVM cases passed under ASan/UBSan with leak detection off. An
installed-header/archive consumer passed 4,096 cells through all eight
steps. On the steady 64³ fixture, every printed numerical column
matched the previous checkpoint with both IC(0) and multigrid.
