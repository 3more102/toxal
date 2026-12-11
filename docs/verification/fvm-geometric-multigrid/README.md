# Geometric multigrid for Cartesian finite-volume heat

Set `problem.geometric_multigrid = true` for steady heat, or
`problem.spatial.geometric_multigrid = true` for transient heat, and leave
`SolverOptions::preconditioner` at `None`. This uses one symmetric
V-cycle per outer PCG iteration; it is not combined with IC(0) or Jacobi.
Default behavior is unchanged. The solver still certifies its true CSR
residual using the caller's tolerance. A failed steady solve does not
produce fluxes; a failed transient increment is not committed. A transient
run constructs one hierarchy for its fixed matrix, not one per step.

## Discrete operator

Each coarse cell groups up to two cells along each axis. Odd last rows
and columns form smaller aggregates, and strips are allowed. Prolongation
copies a coarse correction to its fine cells; restriction is its
transpose, the **sum** of fine residuals. For the existing five-point
operator, `A_c = P^T A_f P` is again five-point. This retains the assembled
resistive face couplings and the diagonal contributions from thermal
anchors and storage rather than rediscretizing material averages.
Forward and backward Gauss–Seidel are adjoint sweeps; the coarsest
one-cell equation is solved directly. Scratch storage is private to a
solve or transient integration and reused for each cycle. Coarse
accumulation uses the platform's `long double`; nonpositive pivots and
unrepresentable coefficients are rejected.

In exact arithmetic, for a level with `A = D + L + L^T`, let
`B = (D+L)^-1`, `E = I - BA`, and let `M_c` denote the inverse action at
the next level. The V-cycle applied from zero is
`B^T D B + E^T P M_c P^T E`. The first term is positive definite for
positive `D`, and the second is positive semidefinite when `M_c` is
positive definite; induction begins with the scalar solve. Fixed linear
work and the transpose transfer are important for PCG.

The measurements here are specific to orthogonal 2D scalar-conductivity
finite-volume heat. The common hierarchy now also has a
[separately verified seven-point 3D finite-volume path](../fvm-geometric-multigrid-3d/README.md).
Neither path accelerates the 3D FEM solver or arbitrary CSR matrices. The aggregation is not guaranteed to
give mesh-independent iteration counts, and extreme aspect ratios or
material contrasts may still favor other preconditioners. No MPI, GPU,
native Windows or commercial-solver comparison was measured.

## Reproduce

Linux, from the repository root after a Release build:

```sh
for case in heat transient; do
  c++ -O3 -DNDEBUG -std=c++20 -Iinclude \
    "verification/experiments/verify_fvm_${case}_scale.cpp" \
    /path/to/build/libtoxal_core.a -o "/tmp/toxal-fvm-$case"
done
# The omitted argument selects IC(0); pass mg for the same fixture with MG.
taskset -c 8 /tmp/toxal-fvm-heat 384
taskset -c 8 /tmp/toxal-fvm-heat 384 mg
taskset -c 8 /tmp/toxal-fvm-transient 384
taskset -c 8 /tmp/toxal-fvm-transient 384 mg
```

## Numerical verification

- A manufactured nonseparable sine field remains second order on
  16, 32 and 64 cells per side. RMS errors are 7.2321e-4, 1.8074e-4
  and 4.5181e-5 K with either preconditioner at the shown precision.
- A 100:1 layered plate, anchored by a prescribed temperature and a
  convective film, matches the analytical series-resistance temperature
  and flux on a 13-by-19 grid and a 13-by-1 strip. Both use unmatched
  aggregate edges and a layer interface that is not aligned at every
  coarser level.
- On an odd 29-by-13 insulated grid, the transient solve matches the
  independently derived Crank–Nicolson amplification of a discrete
  Neumann mode, preserves energy, and constructs the hierarchy once.
- A one-iteration cap rejects the steady field for flux reporting and
  leaves the transient's last accepted state unchanged. A conflicting
  standard preconditioner is rejected rather than silently overridden.
- A direct inverse-action test on a heterogeneous 9-by-7 grid verifies
  symmetry, positive products, additivity and repeatability with reused
  scratch. Deliberately removing the transpose sweep made the two
  adjoint products differ (0.24273 vs 0.280435) and failed this gate.

GCC 14.2 Linux Release passed all 18 CTest groups, including 575 unit
cases. Ten focused steady/transient FVM cases passed with ASan and UBSan
on the modified implementation and test files (leak detection off). A
separate consumer compiled with the installed headers and archive solved
a 1,024-cell layered grid.

## Paired performance

Both algorithms ran through the same Release binary and tolerances on
one pinned logical CPU (CPU 8, Intel Xeon Platinum 8573C, Linux x86-64,
GCC 14.2). Four fresh-process pairs per case and size alternated IC(0)
first and MG first. Elapsed time is the median measured solver API call,
including assembly, setup and physical balance checks; the transient
fixture runs eight steps. Memory is the maximum `wait4` RSS across the
four processes and includes process startup; the smallest runs are at
the measurement floor. This is a same-host comparison of the two options,
not a timing comparison across Toxal versions or hosts.

| case | DOFs | IC(0) time (s) | MG time (s) | IC(0) iters | MG iters | IC(0) max RSS (KiB) | MG max RSS (KiB) | Median paired time reduction |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| heat | 16,384 | 0.167 | 0.059 | 237 | 56 | 9,088 | 9,088 | 64.8% |
| heat | 65,536 | 1.133 | 0.330 | 464 | 79 | 20,488 | 20,488 | 69.0% |
| heat | 147,456 | 3.395 | 0.855 | 675 | 97 | 44,172 | 44,168 | 74.8% |
| transient | 16,384 | 0.435 | 0.170 | 768 | 200 | 9,088 | 9,088 | 58.2% |
| transient | 65,536 | 3.018 | 0.901 | 1511 | 288 | 23,692 | 23,560 | 70.2% |
| transient | 147,456 | 10.080 | 2.528 | 2232 | 352 | 51,080 | 51,080 | 75.6% |

On the largest paired grid, all four MG runs were faster in each
fixture, with materially unchanged peak RSS. The steady layered case
had maximum absolute temperature error 9.88e-10 K and maximum local
balance defect 1.33e-10 W with MG. The transient mode had maximum
temperature error 1.71e-13 K against the exact time-discrete solution
and maximum global/local step defects 4.67e-16 / 1.06e-15 J. The
temperature fields need not have identical bits across preconditioners.

The IC(0) control reproduces every printed numerical column from the
previous implementation on both fixtures at all three shared sizes
(24 fresh control runs; not a full field-vector hash comparison).

## One-million-DOF witness

A separate single MG run for each fixture used 1,048,576 cells/DOFs.
The steady layered plate took 11.194 s (155 iterations; 304,520 KiB
peak RSS); maximum temperature error was 2.10e-9 K and net wall
imbalance was 5.02e-10 W. The eight-step transient case took 34.299 s
(610 total iterations; 353,672 KiB peak RSS); max error vs the exact
time-discrete solution was 1.14e-13 K and max global/local step defects
were 1.09e-15 / 1.09e-15 J. Neither is an endurance result. No IC(0)
control at this size was measured, so these are capacity measurements,
not speedup estimates.

See also [direct canonical CSR assembly](../fvm-ordered-csr/README.md).
