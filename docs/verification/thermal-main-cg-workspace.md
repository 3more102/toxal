# Reuse of the conjugate-gradient recurrence workspace

The CG solver previously allocated full-size product and preconditioned
residual vectors every iteration. It also kept the initial matrix product
alive across the solve and allocated two additional vectors when checking
the true residual before convergence. The revised solver uses the product
buffer for the preconditioned residual once the product is no longer
needed. It writes the true residual into the residual vector because the
recursive residual is no longer used on any return or restart from that
check. With no preconditioner, the preconditioned state reads the
residual directly. IC(0)'s existing triangular arithmetic works on the
provided vector after the normal dimension and finiteness check. The
public CSR/IC/CG interfaces and object layouts are unchanged.

Tests exercise convergence with all three preconditioners, exact starting
guesses, a forced one-iteration rejection, unchanged caller inputs and
a true-residual replacement when a binary64 recurrence rounds to zero.
The one-row benchmark gives a recomputed residual of 2^-57 after the
first step, then converges to true residual zero after the second step
on the witnessed Linux Release build.

## Allocation and endurance reproducer

```sh
TOXAL_CG_REPEATS=500 verification/experiments/run_cg_workspace.sh \
  PARENT_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY
```

Both checkouts must be built in Release with their libraries under
`build/`. The 256 × 256 diagonally dominant stencil uses a manufactured
solution and an independent stencil residual. First-time cache build is
excluded; measured allocations are ordinary scalar `operator new`
requests of at least 524,288 bytes made during successful solver calls,
not resident memory, frees, or all process allocation traffic. The
one-iteration controls have the same matrix and are checked separately
outside the allocation measurement. Each long run checks that all
repetitions produce the exact same solve and exhaustion control as the
first repetition. Sampled RSS is read from Linux procfs throughout the
run; sampling is not a peak-RSS measurement.

For thermal replay, build the existing
`verification/experiments/verify_main_dynamic_capacity_3d.cpp` against
the candidate library and run under `ulimit -v 8192000` with arguments
`100000000 moving extreme heat.trace`. Compare the binary field trace and
physical/CG CSV columns with the parent under the same address-space
limit, not a RAM cap.

## Recorded checks

Linux Release against parent `b02cd7e`, implementation `57cc34a`;
52/52 CTest groups and 495/495 unit cases passed. On 15,728,640
tetrahedra under the 8,000 MiB virtual cap, the 64,300,824-byte
three-field trace and all physical/CG columns matched the parent.
The SHA-256 is
`71b91ae29f19082fea0b7b95b7b490c9486b81d5fe07fcd999e51345a524c188`.
Both builds took 933 CG iterations, with max analytical field error
6.18e-11 K, direct wall-flux energy error 2.06e-11 J, and balance
residual 1.09e-11 J. Peak resident memory was effectively unchanged
(6,482,772 vs. 6,482,928 KiB); virtual peak was 8,127,304 KiB for both.
This does not establish a thermal peak-memory or wall-time improvement.

Each build executed 1,500 converged solves and 1,500 expected cap
rejections in one process, over 428 s total comparison wall time,
including build and witness overhead. The converged solves took 203.89 s
on the parent and 201.86 s on the candidate. The observed allocation
changes were:

| Preconditioner | Iterations across 500 solves | Parent large allocations | Candidate large allocations |
| --- | ---: | ---: | ---: |
| None | 46,000 | 95,000 | 2,000 |
| Jacobi | 46,000 | 95,500 | 2,500 |
| IC(0), warmed cache | 14,000 | 31,000 | 2,000 |

Fields, convergence reports and stopped-iteration results agreed
bit-for-bit (trace SHA-256
`03d85f32c7a9ecc22b54f27b67fd14229e6ea0dab6295c48fa501ac1a27c44d9`).
Maximum solution error was 2.10e-10, maximum independent residual
4.09e-9, and within each mode sampled RSS rose by no more than 44 KiB
above its first sample. This is a minutes-long repeated case, not
an hours-long or large-mesh endurance certification.
