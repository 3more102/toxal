# Streamed thermal CSR with one separately added Robin film

The transient solver now projects the implicit system and computes the RHS
without materializing a volume-sized CSR for a single separately added Robin
film. It streams canonical rows through the same Dirichlet projection and
row-dot used by the two-operand paths. For a row, the operation is still
`M + s*(K+R)`: the inner coefficients are rounded, checked and zero-pruned
before applying the outer scale. This is not three independent matrix-vector
products. The route with both separately added static and time-dependent films
retains the existing materialized fallback.

The numerical tests compare canonical bit patterns, reaction rows,
Dirichlet couplings, cancellation, denormals, nonfinite input propagation,
and rejection of an overflowing inner sum even when the outer scale is zero.

## Linux reproduction

Build Release static libraries from baseline `8e489e1` and this revision.
Compile the same `verify_main_dynamic_capacity_3d.cpp` witness against each
library (using the same headers), then run each executable in a fresh
process. For each `wide`, `huge`, and `ultra` profile:

```sh
(ulimit -v 7782400; ./before 100000000 moving "$profile" before.trace 2 --ledger before.ledger)
(ulimit -v 7782400; ./after 100000000 moving "$profile" after.trace 2 --ledger after.ledger)
cmp before.trace after.trace
cmp before.ledger after.ledger
```

These cases use two time-dependent capacity steps, contrast 1e8,
mixed Dirichlet/Robin conditions, and independently checked temperature,
geometric wall energy, closure and CG residual. Peak RSS is for one
process; the virtual cap is not a RAM limit.

For a separate one-step 30,081,024-element check on Linux:

```sh
TOXAL_SCALE_CAPACITY=static TOXAL_SCALE_VA_CAP_MIB=8800 \
  verification/experiments/run_thermal_scale30_probe.sh "$PWD" /tmp/toxal-scale30
```

The static-capacity option keeps the same manufactured temperature and
time-dependent source and Robin boundary, but removes the time variation
of the heat capacity and adjusts the manufactured source accordingly.
It is not a matched dynamic-capacity comparison or a long soak.

## Verified dynamic-capacity scale curve

Linux x86-64, GCC 14.2 Release, one process per size and build.
Every accepted field and diagnostic row was byte-identical to the
materialized control on all three meshes.

| Tetrahedra | Peak RSS before (KiB) | Peak RSS after (KiB) | Change |
| ---: | ---: | ---: | ---: |
| 786,432 | 295,616 | 256,388 | −13.3% |
| 6,291,456 | 2,360,544 | 1,952,704 | −17.3% |
| 9,437,184 | 3,618,676 | 2,920,784 | −19.3% |

The largest case recorded 143.17 s before and 156.64 s after for a
single pair, so the lower memory should not be represented as a speed
win. Its field error was 8.92e-12 K, geometric wall-energy error
1.41e-11 J, and energy closure error 1.34e-11 J. A separate 786,432
element four-step smoke also matched its native v2 restart suffix and
rejected forced CG failure and corrupted checkpoints. All 52 CTest
groups and 514 unit cases passed.

## 30.08 million tetrahedra: one static-capacity step

The Linux harness verified one step on a 128×128×306 brick subdivision
(30,081,024 tetrahedra; 5,108,787 nodal values). The material capacity
was time-independent; the source and Robin film still varied with time.
The virtual-address cap was 8,800 MiB. Peak RSS was 6,567,000 KiB
(about 6.26 GiB) and peak virtual size was 6,637,488 KiB. Solver
runtime excluding evidence callbacks was 361.531012482 s. The accepted
step used 578 CG iterations and a true residual of 0.9550152664 times
the allowed gate. Independent maximum temperature error was
1.8839685e-10 K, independent geometric wall-energy error
8.3001142e-12 J and energy closure error 5.0151772e-11 J.
The two-frame trace SHA-256 is
`83fc600eee0489ceba3347e5d910d4b0f56c6cb6a3ff0cc4524a2ef2d9518f0b`.

This met the one-step Linux scale probe. The 30M time-dependent capacity
variant, native Windows and the one-hour endurance gate are unverified.
