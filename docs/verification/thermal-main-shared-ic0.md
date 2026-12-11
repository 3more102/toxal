# Reusing the sealed CG matrix instead of copying its CSR

The fixed/adaptive heat step now publishes the projected matrix as an
immutable, shared-owned CSR. An internal CG cache retains that same owner
alongside the IC(0) factor instead of copying the full CSR for equality
checks. The existing public `CachedConjugateGradient` is unchanged and
continues to snapshot matrices owned by arbitrary callers.

Pointer identity is enough only when it is the same sealed matrix.
Distinct objects still require exact dimensions, pattern, and coefficients
before reusing the factor. On an equal but distinct object the cache
adopts the current owner, avoiding retention of both full arrays. Changed
values rebuild the factor, and an unsuccessful factor construction leaves
the old key and old factor available. Jacobi and unpreconditioned CG still
use the ordinary path. No IC(0) pivot rule, residual formula, solver
tolerance, or public type layout is changed.

The new ownership regression checks a separately constructed equal CSR,
a one-ULP change, bad IC(0) input followed by recovery, residuals recomputed
from the changed CSR, a null handle, and the Jacobi path. It also verifies
that prior equal arrays are released once cache ownership switches.

For the large fixed-step and adaptive suite, build the previous and
candidate Release archives, then run:

```bash
TOXAL_LARGE_PROFILE=max TOXAL_MIXED_PROFILE=mixed-mega TOXAL_CHECK_ADAPTIVE=1 \
  verification/experiments/run_main_step_workspace.sh PREVIOUS_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY
```

The max grid has 12,582,912 tetrahedra (128³ boxes) and 2,146,689 nodes.
As before, reported address-space ceilings are not RSS ceilings.

## Observations

The 12.58M-element case with 10⁸:1 conductivity contrast and time-varying
capacity advances two Crank–Nicolson steps. Both archives converged in
859 total iterations and emitted bit-identical fields (51,520,536 bytes,
SHA-256 `3fb9e344f409ae24340790c0437f78e8cbf0e5331c6c9fb497d560da8393ed07`).
Maximum nodal error was 7.02e-11 K, direct independently evaluated wall
energy error 1.19e-11 J, and discrete closure 2.34e-12 J.
Peak RSS dropped 340.5 MiB, from 5,578,160 to 5,229,524 KiB (~6.3%).
The virtual peak fell from 5,889,400 to 5,395,544 KiB. Other processes
were sometimes active; the reported solver sample times do not
establish a speedup.

The 4.72M mixed workload also produced bit-identical fields and ledgers
in 534 iterations. RSS went from 2,445,880 to 2,261,796 KiB (179.8 MiB
less). Under an identical 2,750 MiB virtual limit, only the candidate
completed; the baseline threw `std::bad_alloc` after its two correct
fields (13,046,592 bytes, bit-identical to the candidate prefix). The
negative-final-conductivity control retained its previously identical
two-frame prefix.

The independent 24,576-element dynamic-material adaptive case yielded
the same complete trace (including the two rejected attempts, 25 accepted
steps, and IC(0) build counts) and maximum balance residual 1.16e-14 J.
All 52 CTest groups passed (488 unit cases).

At an identical **5,500 MiB virtual address-space cap** the new 12.58M
build reproduced the entire uncapped trace and all diagnostics. The
previous build stopped with `std::bad_alloc`; its two valid frames
(34,347,024 bytes) exactly matched the corresponding prefix. To repeat both
capped cases, set `TOXAL_MIXED_VA_CAP_MIB=2750` and add `5500` as
the optional fourth argument to the command above.
