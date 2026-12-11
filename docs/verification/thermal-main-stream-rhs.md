# Streamed right-hand product for transient heat 3D

The thermal step needs `[M_old - (1-theta)*dt*K_old] * T_old`,
not a second complete sparse system. The no-film-adjustment path now
merges and evaluates one canonical row at a time. Its two capacity-sized
arrays are therefore bounded by the widest merged row, rather than
the complete sparse matrix. The implementation is **not**
`M_old*T_old - (1-theta)*dt*(K_old*T_old)`: it first rounds and drops
merged coefficients exactly as before and sends the surviving entries
to the same canonical-row dot routine, including its exact fallback for
dangerous finite cancellation, overflows and subnormals.

On construction of a new operator cache entry, a validation-only merge
still checks every RHS coefficient before the per-step prescribed-value
callbacks run. The timestep cache continues to key on both immutable
endpoint matrices and the film snapshots. When the RHS stiffness
needs a separately assembled previous-time Robin-film adjustment, the
existing materialized path remains in place. No public interface or
data layout changes. A cache hit still evaluates the already available
old-time operands row by row: memory is traded for extra sparse merge
work compared with a previously materialized RHS.

The row cases check cancellation of individually overflowing binary64
products, retained subnormals, zeros, dropped columns with nonfinite
state values, empty rows, mismatched state length and late coefficient
overflow. Integration runs compare dynamic-capacity, mixed dynamic-film,
adaptive, and last-quadrature-point invalid-capacity cases.

## Reproduction

Build both checkouts in Linux Release, then run:

```sh
verification/experiments/run_main_stream_rhs.sh \
  PARENT_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY LINUX_VA_CAP_MIB
```

The parameter sets a per-process Linux virtual-address limit in MiB,
not a RAM guarantee. The verifier compares exact output fields and
physical/CG diagnostics to the reference at 8,000 MiB and checks the
prefix from any same-limit parent rejection. Large jobs are sequential.

## Recorded thermal result

Linux Release, parent `ecb8d71`, implementation `92140f8`. CTest
52/52 and 497/497 unit tests passed.
At 15,728,640 tetrahedra and 8,000 MiB virtual-address limit, all three
fields (64,300,824 bytes) and the physical/CG summary matched the
parent exactly. Field trace SHA-256:
`71b91ae29f19082fea0b7b95b7b490c9486b81d5fe07fcd999e51345a524c188`.
Both reported 933 iterations and field/independent wall-energy/closure
errors of 6.18e-11 K, 2.06e-11 J, and 1.09e-11 J. Process peaks were
effectively unchanged: parent/candidate RSS 6,482,928/6,482,864 KiB,
and virtual 8,127,304/8,127,308 KiB. No whole-solver memory or timing
win is established for this profile. The candidate under 7,500 MiB
failed allocation in the second step; the 42,867,216-byte valid prefix
matched the successful run exactly (SHA-256
`6ae12ebb530865b8cd579432291910df5acb1f403d07ba726e87a053dd6c053f`).

The 786,432-row independent dyadic stencil accounted for four
mesh-sized scalar allocation requests totaling 150,994,952 B
(144 MiB plus eight bytes) in the materialized operation, versus one
6,291,456 B (6 MiB) result-vector request in the streaming operation.
Requests smaller than one field vector and matrix fixture construction
are excluded. All values passed the hand-written stencil oracle, and
the resulting bytes were identical (SHA-256
`a45384108a9b402e5c5ebdc0ce34296354bbe209998565ebe51d0296b7163e4e`).
This is a stage-level allocation count, not process RSS.

The 4,718,592-cell mixed dynamic-film trace and complete energy/CG ledger
matched bit for bit (SHA-256
`1ab29be9c3488e97d5794c0d282d4332b0e7a14ffc58980f0d097564c00517d9`).
The 24,576-cell adaptive run matched across 25 accepted and two rejected
steps, including its counters and energy history (SHA-256
`3ff81590dce030facd69d8346fec1ac2060393793e19700faf6fe5533f616c0c`).
An invalid capacity at the final sample (3,145,728) of the resumed
786,432-cell mesh rejected the step with no evolved field or ledger row.
The initial-field prefix was byte-identical (SHA-256
`34cdfbf16b2f77ff39d3b1657656f8d77026b44236d2c841d4f53df343464841`).
