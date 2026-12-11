# Adaptive transient 3D Cartesian heat

`toxal::fvm::solve_adaptive_transient_heat_3d` integrates the existing
cell-centred finite-volume thermal system to a prescribed endpoint using
Backward Euler (order one) or Crank–Nicolson (order two). The fixed-step
interface is unchanged. Geometry, conductivity, capacity, source and
boundary values are stationary; boundary functions are sampled once.
Time-dependent loads, nonlinear properties and unstructured meshes are
outside this API.

From the same accepted starting field, it computes one full step and two
half steps and compares their endpoint fields. With method order `p`, the
estimate is `max(abs(T_half2 - T_full)) / (2^p - 1)` in kelvin. This is a local
asymptotic error estimate, not a guaranteed global error bound. Accepted
states use the actual two-half-step solution, not a Richardson
extrapolation; the energy ledger includes both retained implicit
substeps, using their own endpoints. A discarded full step contributes no
heat or storage to that ledger. Linear nonconvergence, the half-step
energy gate or an excessive local error discards the entire candidate.
Temperatures, time and the published ledger remain at the previous
accepted endpoint; every attempted macro step retains its disposition.

The bounded controller halves a rejected macro step and can double an
accepted one when its estimated error is a small fraction of the budget.
The last step can be clipped below the configured minimum to land on the
requested final time; a rejected remainder does not bypass the minimum.
Bounded attempts and loss of representable time report explicit states.
The PCG tolerances must be chosen small enough to resolve the requested
thermal error. Crank–Nicolson's known stiff-mode oscillations and
step-doubling's asymptotic assumptions remain relevant.

The method uses **one grid preparation** and shares one operator setup
between the two half steps. It currently constructs the two time-step
operators sequentially per attempt, avoiding simultaneous large
hierarchies but not retaining a hierarchy across attempts. It is
a reliability/automation feature, not a claim of faster runtime than a
well-chosen fixed step.

## Reproduction

Build the Release core, then compile and link
`verification/experiments/verify_fvm_adaptive_3d.cpp` against
`libtoxal_core.a` with C++20. Run (for example) `./verify 32 0.0001` and
`./verify 32 fixed:64`. The fixture uses a unit cube with insulated
walls, scalar unit material constants, and a superposition of two exact
cell-centred cosine eigenmodes. It computes both the exact product of
variable-step implicit gains and the independent continuous-in-time
**semi-discrete** exponential. These isolate integration error from
spatial discretization error. Peak RSS is the child process's Linux
`wait4` measurement.

## Observed results

Single pinned Linux logical CPU, AMD EPYC 9V74, GCC 14.2 Release.
Units below distinguish the requested local thermal tolerance from the
measured global endpoint error against the semi-discrete exponential.

| Cells | Requested local K | Accepted substeps | Rejected attempts | Global endpoint K |
| ---: | ---: | ---: | ---: | ---: |
| 4,096 | 1e-3 | 28 | 5 | 2.4383e-4 |
| 4,096 | 1e-4 | 58 | 6 | 7.0487e-5 |
| 4,096 | 1e-5 | 114 | 7 | 1.8916e-5 |
| 262,144 | 1e-4 | 58 | 6 | 7.1341e-5 |

The 262,144-cell case took 20.93 s and peaked at 91,028 KiB RSS. Accepted
half steps ranged from 0.1953 ms to 6.25 ms; the maximum error against the
variable-step discrete product was 2.274e-13 K. Maximum domain and cell
energy defects were 7.158e-16 and 1.639e-17 J, respectively.

At 32,768 cells (two repeats each), adaptive integration at 1e-4 K local
tolerance had 7.111e-5 K endpoint error and 1.684 s median. A fixed grid with
18 steps selected using this analytic benchmark had 6.881e-5 K endpoint
error and 0.336 s median. A fixed 64-step grid was more accurate than
either and took 0.842 s median. The adaptive run automates local error
control but paid for 70 hierarchy builds and the full-step trial solves;
it is not a performance improvement for this fixture. The fixed-step
public path retained the same 4,096-cell field/ledger diagnostic fingerprint.

Unit cases independently check both methods and temperature convergence,
single sampling of stationary data, the time and energy ledger, final
clipping, rejected second half steps, exhaustion, time resolution, and
PCG nonconvergence. This is a serial scalar thermal case, not a vendor,
FEM, GPU, MPI, Windows or endurance result.

## Optional exact-step operator cache

Set `reuse_step_operators=true` to allow two matrices plus their factors or
multigrid hierarchies to remain live. Exact positive durations key the
cache within one integration; geometry, theta, capacity and solver
options are constant. A third key evicts the older entry before allocation.
There is no approximate duration key, unbounded entry growth, cross-call
cache, or change to error and energy acceptance. The default still uses
one live operator with no inter-attempt cache. `matrix_builds` reports
actual setups, including rejected attempts.

The same benchmark accepts `--reuse`. On one pinned Intel Xeon Platinum
8573C logical CPU, GCC 14.2 Release, paired alternating runs compared
uncached and cached modes within the same binary:

| Cells | Pairs | Hierarchies | Median API time (s) | Median peak RSS (KiB) |
| ---: | ---: | ---: | ---: | ---: |
| 32,768 | 3 | 70 → 30 | 1.941 → 1.684 | 12,988 → 18,628 |
| 262,144 | 2 | 70 → 28 | 22.117 → 20.048 | 91,022 → 134,680 |

All non-setup numerical benchmark columns were identical. Targeted MG
and IC(0) tests additionally require exact fields and energy ledgers.
The largest case was 9.4% faster while using 48.0% more peak resident
memory. This opt-in is therefore for runs with memory headroom; it is
not a blanket performance improvement and is not compared to the
different-host baseline in the previous section.
