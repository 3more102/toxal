# Experimental CPU overlapping additive Schwarz

`toxal/linalg/additive_schwarz.hpp` exposes a bounded parallel domain
decomposition preconditioner for the existing native CG solver.
Supply one contiguous numeric core label (starting at zero, no empty labels)
for every matrix DOF. Graph neighbors expand each core by exactly 0, 1 or
2 hops. Core and expanded sizes are checked against an explicit maximum
(1..512); no unbounded dense inverse or global dense matrix is allocated.
Global matrix must be finite, exactly symmetric, and SPD for CG; positive
local Cholesky pivots are checked but do not certify global SPD.

For core expansion R_i and local principal matrix A_i = R_i A R_i^T,
the fixed additive inverse is

```text
M^-1 r = sum_i R_i^T A_i^-1 R_i r
```

Each local solve uses a packed lower Cholesky factor; no explicit inverse.
Every core covers its own nodes, and every local SPD inverse acts
positively, so the sum is SPD in exact arithmetic. Overlap adds duplicate
contributions deliberately; this is full additive Schwarz, not restricted
Schwarz or multiplicative sweep.

A bounded team of 1..32 actual CPU participants (including the caller)
executes independent factor builds and subsequent solves. Workers are
created once per solve, sleep between local tasks, and join at teardown;
a partial launch or factor failure joins all started workers before
propagating the exception. Each block has private work storage.
Gather happens serially in fixed block/index order, independent of
scheduling; ordinary nearest-rounding serial and parallel results are
bitwise reproducible. Non-nearest rounding uses one worker.
The native CG algorithm retains original-system true residual and
curvature checks. The solver's preconditioner option must be None.

Returned diagnostics give core/expanded sizes, stored lower-factor
entry count, actual worker count, and actual inverse applications.
The standalone inverse diagnostic constructs its own factors/team anew.
No coarse-level correction: this one-level method need not be optimal
on large domains, and overlap, dense local factor cost, synchronization
and deterministic gather trade off against iterations/time/memory.
No GPU, automatic mesh partitioner, physical/hardware certification.
