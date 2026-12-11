# Fixed-step conservative transient finite-volume heat

`toxal::fvm::solve_transient_heat_2d` uses the existing Cartesian
two-point face geometry with positive per-cell volumetric capacity
in J/(m³ K). Conductivity, imposed flux, temperature/ambient, film
coefficient and source values are constant in time. The initial
cell field can be nonuniform. Backward Euler is the default;
Crank–Nicolson uses the arithmetic mean of endpoint heat rates.
Positive storage makes insulated or pure prescribed-flux transient
problems well-posed. The corresponding steady solver still rejects
unanchored boundaries.

For an outward cell rate `q(T)` and constant generation `g`,
the code solves for an increment rather than subtracting large
absolute heat contents:

```text
(M/dt + theta*K)*delta_T = g - q(T_old),  K = derivative of q
T_trial = T_old + delta_T
stored_J = M*(T_trial - T_old)
balance_J = dt*[g - (1-theta)q(T_old) - theta*q(T_trial)] - stored_J
```

`M` contains cell volumes times volumetric capacity; theta is 1
or 1/2. Each step recomputes the oriented fluxes and independently
evaluates the physical energy terms from the represented field.
The outward ledger includes only boundary rates, not the sum of
large cancelling interior terms. The result keeps the last accepted
field and compact energy rows. A failed linear solve or an optional
absolute defect limit (global or individual cell) cannot commit its
trial step. The immutable sparse operator is constructed once for
a fixed run, and the IC(0) factor is reused without borrowing a
mutable matrix or making separate CSR owners per step.

This is a fixed-step linear conduction method. Crank–Nicolson
does not imply global monotonicity for large steps, and there is
no adaptive stepping, transient anisotropy, nonlinear capacity,
or radiation support in this API.

## Independent checks

1. In an insulated body with position-dependent capacity and
   proportional generation, an exactly uniform 7 K/s rise stores
   all generated energy. Both time schemes are tested.
2. A cosine mode on the cell-centered insulated grid has the
   exact semi-discrete decay rate (4\sin^2(\pi/(2N))/h^2) for
   the unit diffusivity fixture. Time convergence against its
   continuous-in-time exponential reference isolates temporal
   error from spatial error.
3. One-cell convection is independently solved as a first-order
   lumped ODE. A deliberately too-small energy budget and a forced
   one-iteration linear cap preserve the initial state and publish
   no accepted row.

| Method | 10 steps max error (K) | 20 steps | 40 steps | Measured order |
|---|---:|---:|---:|---:|
| Backward Euler | 0.02601386 | 0.01323430 | 0.00667462 | 0.97–0.99 |
| Crank–Nicolson | 8.854389e-4 | 2.209216e-4 | 5.520313e-5 | 2.00 |

The largest absolute global step defect was 6.22e-15 J in this
temporal refinement test. The errors use a semi-discrete rather than
continuum reference. The separately compiled pre-change steady solver
and refactored steady solver gave identical reported fields/flux error,
residual, iteration count and balance metrics on four wall grids
(4,096 through 147,456 cells); this is not an exact field-vector
comparison or an A/B time claim.

## Scale and reproduction

Three fresh Linux GCC 14.2 Release processes per grid, one pinned
logical CPU of an Intel Xeon Platinum 8573C, eight Crank–Nicolson steps
each. Function time includes geometry, assembly, IC(0), all solves and
energy verification; peak resident memory includes the whole process.

| Cells / DOFs | Median function time (s) | Total CG iterations | Peak RSS (KiB) |
|---:|---:|---:|---:|
| 16,384 | 0.3688 | 768 | 9,088 |
| 65,536 | 3.0537 | 1,511 | 23,560 |
| 147,456 | 10.2120 | 2,232 | 51,080 |

Every run used a single factor build. The largest grid's maximum
difference from the exact **time-discrete** cosine amplification was
2.28e-13 K, with absolute global/local per-step defects no larger than
2.43e-16 / 1.07e-15 J. This is a different reference than the temporal
convergence test, not a 2.28e-13 K accuracy claim for the continuum.

```bash
c++ -O3 -DNDEBUG -std=c++20 -Iinclude \
  verification/experiments/verify_fvm_transient_scale.cpp \
  /path/to/build/libtoxal_core.a -o /tmp/toxal-fvm-transient
for trial in 1 2 3; do
  for n in 128 256 384; do taskset -c 0 /tmp/toxal-fvm-transient "$n"; done
done
```

Linux Release passed 572 unit cases and all 18 CTest groups (examples
off). Seven focused steady/transient FVM tests passed with ASan+UBSan on
the implementation and test translation units, leak checks disabled.
An installed-header/archive consumer also passed. Native Windows, GPU,
MPI and large endurance runs were not tested for this FVM API.

For the optional PCG V-cycle and paired IC(0) measurements, see
[Cartesian finite-volume geometric multigrid](../fvm-geometric-multigrid/README.md).
