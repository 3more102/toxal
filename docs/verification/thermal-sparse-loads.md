# Sparse prescribed callbacks and compact static-load bookkeeping

The transient heat preparer stores time-dependent prescribed callbacks
only where they exist. A stable ordering by node keeps the previous
ascending-node evaluation order and each node's insertion order when
an explicit and a face constraint both contribute. Empty static
source, Neumann and ambient loads do not allocate nodal arrays. When
present, the preparer still accumulates the individual nodal loads
and their combined RHS in the original order, but retains only the
combined RHS and wide totals after assembly. The diagnostic range
check remains at the normal accepted-step boundary.

The focused tests cover multiple callbacks on one node, a shared
explicit/face prescription, empty loads, and integrated nonzero
constant source. The manufactured dynamic-capacity fixture has no
static source or boundary heat load, so it exercises both reductions.

## Linux reproduction

Build Release static core from the reference `cac6226` and the
candidate in separate checkouts. Run the script in each checkout with
`TOXAL_SCALE_CAPACITY=dynamic` at its stated virtual limit, with fresh
output directories. Compare both field frames and the energy/CG row:

```sh
cmp reference/scale.trace candidate/scale.trace
cmp reference/scale.ledger candidate/scale.ledger
```

The run is one independently checked time step at 30,081,024
tetrahedra. It is not an hour-long endurance result or a product
comparison.

## Results

Linux x86-64, GCC 14.2 Release, one accepted step per run.

| Build | Virtual cap (MiB) | Peak RSS (KiB) | Peak virtual (KiB) | Solver clock (s) |
| --- | ---: | ---: | ---: | ---: |
| Reference | 9,000 | 7,505,560 | 7,575,764 | 348.05 |
| Sparse callbacks/loads | 7,200 | 7,224,620 | 7,296,216 | 368.90 |

Peak RSS fell by 280,940 KiB (3.74%), while both field frames and the
energy/CG row matched byte for byte. The solver ran 575 CG iterations,
with true residual 0.85150 of the allowed gate, nodal error 1.77970e-10 K,
geometric wall-energy error 1.92718e-11 J, and closure 6.09574e-11 J.
The single pair does not establish a runtime improvement and the
reference's configured cap is not its minimum.

The 786,432-element matched case reproduced the same fields and row
data under both builds; the candidate also passed the separate
four-step M1 smoke with exact restart, iteration-limit rejection and
corruption rejection. Linux CTest passed 52/52 groups and 516/516 unit
cases. Native Windows and the one-hour acceptance gate remain unverified.

The same reference executable failed at the candidate's 7,200 MiB
cap with `std::bad_alloc`. It emitted only the 40,870,296-byte initial
field, byte-identical to the candidate's initial frame, and accepted no
step or ledger row. The candidate passed at this exact cap.
