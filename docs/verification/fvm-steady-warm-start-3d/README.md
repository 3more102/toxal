# Seed a nearby steady 3D thermal solve

Use `solve_steady_heat_3d(problem, options, previous_field)` to start
conjugate gradients from an available cell-centered temperature field.
Use the same grid and x-fastest cell ordering. A nonempty span must
contain exactly one finite temperature per cell; it is read, not edited.
An empty span or the existing two-argument call selects the original
zero initial guess. Standard CG preconditioners and geometric multigrid
both support the seed. A failed solve still publishes no face heat rates.

CG's relative tolerance is relative to the initial residual. For a fair
cold-versus-warm comparison, use the same absolute stopping threshold
with relative tolerance zero. Warm starts do not cache operators,
factorizations or multigrid hierarchies. Generating a prior field solely
for warm starting may cost more than solving directly.

With `TOXAL_BUILD_TESTS=ON`, run
`ctest --test-dir <build> -R toxal_fvm_steady_warm_start_3d -V`.
The executable accepts an even mesh width and either `cold-first`
or `warm-first`, so repeated pairs can alternate order. The reference
is exact layer resistance for a 1 m cube with conductivities 0.5 and
20 W/(m K), left wall at 310 K, right convection coefficient 4
W/(m² K), and all other walls insulated. The available seed comes
from the previous 290 K ambient solution; the new ambient is 290.1 K.
Both results must satisfy the common 1e-8 absolute residual threshold,
independent analytical cell temperatures, and a net heat balance.
The timed calls exclude the old solve but include setup for each new
solve. This measures continuation on one thermal fixture, not arbitrary
meshes or workloads.

## Measured Linux Release results

GCC 14.2, Xeon Platinum 8573C, one logical CPU, 512 MiB virtual-memory
cap. Both methods use the same true-residual gate and are separately
checked against the analytical solution. Negative changes mean the
seeded run was slower in this sample.

| Cells | Pairs | Cold → seeded iterations | Median paired wall-time decrease |
|---:|---:|---:|---:|
| 32,768 | 4 | 28 → 20 | −21.03% |
| 262,144 | 4 | 39 → 27 | −8.57% |
| 884,736 | 2 | 47 → 32 | 0.45% |

The large cold/seeded temperature errors were 2.727e-8 K and 5.903e-9 K;
absolute global energy defects were 6.684e-9 W and 2.927e-8 W. Fewer
iterations did not provide a meaningful wall-time improvement here.
The phase measurements below isolate where time is spent. Default
initialization is unchanged; native Windows and endurance are untested
for this specific experiment.

## Profile the individual solve phases

Pass a `SteadyHeat3DTimings` record as the fourth API argument, or use
`toxal_fvm_steady_warm_start_3d 96 cold-first --profile`. It appends grid,
assembly, multigrid hierarchy construction, linear solve, and heat
audit elapsed seconds, first for the cold solve and then for the seeded
solve. These non-overlapping steady-clock intervals exclude teardown
and outer bookkeeping. Grid time includes boundary callback evaluation,
assembly time includes right-hand-side allocation, and for other
preconditioners (including IC(0)) their setup remains in the linear
solve interval. A nonconverged result leaves the heat-audit phase at
zero and emits no flux fields. Profiling is opt-in and changes no
numerical stopping or diagnostics.

Four profiled 884,736-cell pairs (same Linux host type, one pinned
logical core, 512 MiB virtual cap) showed:

| Phase | Cold median (s) | Seeded median (s) |
|---|---:|---:|
| End-to-end solve call | 2.694 | 2.686 |
| Grid and face preparation | 0.019 | 0.025 |
| CSR/RHS assembly | 0.086 | 0.105 |
| Geometric-multigrid hierarchy | 0.149 | 0.171 |
| Preconditioned CG | 2.436 | 2.363 |
| Heat/flux audit | 0.016 | 0.015 |

Median phase times need not sum to the median total. The CG interval
dominates despite the lower seeded iteration count; the data do not
support blaming most of the remaining time on repeated setup. Profile
within CG before committing to an operator-cache redesign.

### Inside preconditioned CG

The optional record exposes a nested `cg` breakdown: setup, CSR
matrix-vector products, and preconditioner applications, with counters
for products, applications and IC(0) factor builds. CSR accounting includes
the initial residual and each true-residual certification. A zero-iteration
solution uses one product and no preconditioner application. Identity
preconditioning has no application to time. In multigrid mode an
application is a whole inverse action, including its internal mesh
transfers, smoothers and coarse solve; hierarchy construction is still
recorded separately. Do not add nested intervals to the outer linear
interval. Its unaccounted portion includes reductions, vector updates,
validation, allocations and profiling overhead.

The experiment's `--profile` output appends five columns per strategy
after the outer phase columns: setup seconds, CSR product seconds,
inverse-action seconds, product calls and inverse-action calls (cold,
then seeded). No-profile output is unchanged. The standalone replay
harness in the recovery evidence records each pair, Linux per-process
peak RSS, and the enforced address-space cap.

On the same 96³ layered benchmark, four alternating order pairs pinned
to one Xeon 8573C logical CPU with a 512 MiB address-space cap gave:

| Quantity | Cold | Seeded |
|---|---:|---:|
| End-to-end solve median (s) | 2.885 | 2.814 |
| Linear solve median (s) | 2.616 | 2.539 |
| CSR matrix-vector elapsed median (s) | 0.997 | 1.406 |
| Multigrid inverse action elapsed median (s) | 1.333 | 0.909 |
| Unattributed within CG median (s) | 0.286 | 0.214 |
| CSR matrix-vector calls | 49 | 34 |
| Multigrid inverse-action calls | 47 | 32 |

Although the seeded solve invoked the CSR product less often, its
aggregate time rose on this fixture, offsetting most of the time saved by
fewer V-cycles. This narrows the next investigation to numerical paths
inside CSR products; it does not identify the cause of their extra cost.
The whole witness (including the prior solve and both strategies)
peaked at 274,984 KiB RSS. Profiled and unprofiled diagnostics matched at
32³, 64³ and 96³. The largest final true residuals were 7.66e-9 and
7.32e-9; the independently checked maximum temperature errors were
2.73e-8 and 5.90e-9 K. This is a profiling result, not evidence of a
general speedup.

### Identify which matrix product is expensive

The matvec timing record separates the initial residual product, search
direction products, and true-residual products (convergence certification,
restarts, iteration limit, or breakdown audit when available). Components
use the same clock samples as the aggregate. A seeded field that already
satisfies the tolerance performs only the initial product. In the
profile CSV, the last six columns per strategy give stage seconds in
that order, followed by the three call counts. The original numerical
fields and profiling columns are still emitted in the same order.

The four matched 96³ pairs gave the following median totals per product
role. The call count for each initial and final product was one for both
strategies; there were 47 cold and 32 seeded direction products.

| Matrix-vector role | Cold (s) | Seeded (s) |
|---|---:|---:|
| Initial residual | 0.032 | 0.438 |
| Search directions | 0.511 | 0.371 |
| True-residual certification | 0.449 | 0.599 |

The seeded search-direction products took less time in aggregate. The
extra cost was measured in the initial and final residual products, not
in the search-direction loop. The profile does not change the numeric
checks or permit skipping residual certification.

A separate diagnostic build with row-route counters, not used for timing,
confirmed zero exact-arithmetic rescues in all search direction products.
At 96³ the initial cold product used zero rescues (zero iterate), while
the seeded initial product used 440,206. True-residual certification used
440,199 cold versus 579,781 seeded. Fast/scaled/guard/no-rescue/exact
counts sum to the number of visited CSR rows for every product role and
diagnostics agree with the normal build at all three scales. The
measurement points to improving the exact arithmetic implementation
while retaining the same range/cancellation guard and certification.
It does not support loosening the acceptance criterion. Peak RSS for the
normal witness was 274,988 KiB; this is a one-process figure for the
prior and both comparison solves, not a per-strategy peak.
