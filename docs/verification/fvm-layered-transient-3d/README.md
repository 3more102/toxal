# Layered orthotropic transient heat on a graded finite-volume grid

This fixture combines an interface-aligned, graded Cartesian grid, a
jump in all three diagonal conductivity entries and a jump in
volumetric heat capacity. All six walls have prescribed nonzero flux,
so no temperature anchor or convection masks errors in the transient
storage term. The piecewise affine initial temperature is

```
T(x,y,z,0) = 300 - q [min(x,L)/kx_left + max(x-L,0)/kx_right] + by*y + bz*z
```

Here `q = 0.22 W/m²`, `L = 0.375 m`, `by = 1.2 K/m`, and
`bz = -0.8 K/m`. The two materials have continuous normal x flux;
transverse wall fluxes change across the material interface, and
opposite faces cancel in net boundary energy. For a cell of
volumetric capacity `C`, the source is `0.75*C*g(t)`, with
`g = 1, 0.25, 1.5` over the prescribed intervals separated at
3/128 and 9/128 seconds. The analytic temperature increment is the
same in every cell and is the time integral of `0.75*g`. A
separate closed form integrates total heat capacity over the two
layer volumes and predicts injected and stored energy independently
of solver attempts and accepted times.

Both adaptive Crank–Nicolson and backward Euler must finish exactly at
1/8 s with five contiguous accepted macro steps, ten retained
half-step ledger entries, and no step crossing a source change. The
exact piecewise-linear response is an identity test, not a claim about
the order of the integrator on nonlinear or smoothly curved histories.

A flipped high-y wall normal checks that conservation alone cannot
certify the intended physical problem: it must maintain the discrete
balance but fail the analytic temperature and net-outward energy
checks. Forcing a single linear iteration must publish neither a
changed field nor an accepted energy entry. All four original modes are CTest cases.

```sh
ctest --test-dir build -R toxal_fvm_layered_transient_3d --output-on-failure
build/toxal_fvm_layered_transient_3d 48 cn
```

The witness reports analytical errors, counts, runtime and a fingerprint
of the accepted field, attempt decisions and complete retained energy
ledger. Linux scale scripts also collect process peak RSS and impose
a reproducible 768 MiB virtual address-space cap.

## Measured results

Linux Release, GCC 14.2, one pinned Xeon Platinum 8573C logical CPU.
Every healthy case below ran twice with matching field, attempt and
ledger fingerprints and matching non-timing diagnostics. Reported time
is the median over those two processes, not a timing regression gate.
RSS is the largest measured peak in each pair.

| Method | Cells | Median wall (s) | Peak RSS (KiB) | Max temperature error (K) |
|---|---:|---:|---:|---:|
| Crank–Nicolson | 13,824 | 0.1244 | 9,344 | 5.68e-14 |
| Crank–Nicolson | 110,592 | 1.9196 | 59,748 | 1.14e-13 |
| Crank–Nicolson | 512,000 | 16.6838 | 270,776 | 1.71e-13 |
| Backward Euler | 13,824 | 0.1790 | 9,344 | 5.68e-14 |
| Backward Euler | 110,592 | 3.3325 | 59,748 | 5.68e-14 |

The five macro steps retained ten half steps with no retry. At the
largest size, injected energy 0.15655517578125 J matches analytical
source; storage error peaked at 2.94903e-16 J, absolute domain balance
defect at 2.94324e-16 J, and maximum per-cell defect at 9.81453e-18 J.
The flipped normal still conserved energy to 1.05e-14 J but incurred
0.15065 K field error. The cap returned the initial field exactly and no
accepted ledger. Linux passed 637 unit cases and 85 CTest groups. All
four fixture cases also passed with ASan/UBSan on the witness and 3D heat
translation unit (other static objects were not instrumented; no leak
check). The source-switch benchmark is not endurance or a Windows result.

## Exact-duration operator reuse

When `reuse_step_operators` is enabled, set
`step_operator_cache_slots` to an integer in `[1, 5]` to select how many
complete operators may be retained. The default remains two slots when
reuse is enabled, and reuse still defaults to off. This is not a byte
budget: each retained entry holds its own CSR plus an IC(0) factor or
multigrid hierarchy as applicable. The least recently used entry is
released before building a replacement. Duration comparisons are exact;
no tolerance or rounding can alias two different time operators.
Material data, boundaries and integration scheme are fixed within a
call. Changes in prescribed load affect the RHS but not the matrix.

In this fixture the coarse/half durations, in units of 1/128 second, are
`(3,1.5), (4,2), (2,1), (4,2), (3,1.5)`. A single exact-duration key
may therefore serve a coarse and a fine solve. With no cache, or
1/2/3/4/5 slots, the expected setup counts are respectively
10/9/9/7/7/5. Numerical equivalence is checked against the uncached
solution with IC(0) and with geometric multigrid, including all
accepted temperatures, attempt diagnostics and per-step energy fields.

Run a bounded Linux comparison using the identical executable and
fixture under several policies. The script rotates execution order,
compares diagnostics and fingerprints, captures process RSS and
reports medians and paired deltas:

```sh
python3 docs/verification/fvm-layered-transient-3d/benchmark_cache_policy.py \
    build/toxal_fvm_layered_transient_3d --csv cache-policy.csv \
    --cpu 8 --limit-kib 786432
```

CPU selection must reference a permitted logical CPU. The executable
also accepts a final cache-size argument; zero disables reuse.

### Policy benchmark result

Linux Release, GCC 14.2, one pinned Xeon Platinum 8573C logical CPU,
768 MiB virtual address-space limit per process. These are medians across
four rotated policy repetitions at 110,592 cells and three at 512,000
cells. Here solver time is measured inside the standalone witness and
RSS is the median process high-water mark (Linux wait4, KiB).

| Cells | Slots | Matrix/factor builds | Median solver time (s) | Median peak RSS (KiB) |
|---|---:|---:|---:|---:|
| 110,592 | 2 | 9 | 1.8184 | 59,760 |
| 110,592 | 3 | 7 | 1.8766 | 79,004 |
| 110,592 | 5 | 5 | 1.7809 | 114,336 |
| 512,000 | 2 | 9 | 14.0336 | 270,792 |
| 512,000 | 3 | 7 | 13.9240 | 360,164 |
| 512,000 | 5 | 5 | 14.9772 | 524,660 |

For the largest case three slots saved 0.78% median paired time (two of
three comparisons), while five slots took 6.72% more paired time (one of
three faster) at nearly twice the RSS. At the smaller size five slots
gave a 2.72% median paired saving (three of four faster), also at nearly
twice the RSS. These short runs do not establish a general speedup.
Keep the default at two slots when enabling reuse and only select a
larger capacity after profiling the intended workload and memory
budget. The data establish the setup-count effect, but do not isolate
the cause of the larger configuration's runtime cost.

All 27 samples match the prior numerical witness exactly, including
field/attempt/ledger fingerprints and analytical errors. The largest
case retains the same 1.71e-13 K field error and 2.94e-16 J absolute
domain closure. The 13,824-cell backward Euler case was run once per
capacity to check identity and setup counts, not timing repeatability.
Linux passed 638 unit cases, 86 CTest groups, and nine focused cases
under ASan/UBSan (3D solver and witness translation units only, with
LeakSanitizer disabled). No endurance or Windows result is implied.
