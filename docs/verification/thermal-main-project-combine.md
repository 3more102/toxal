# Streamed construction of transient Dirichlet operators

Previously the step cached a full unconstrained sparse left-hand operator
and a second full-size projected system, although reaction diagnostics read
only the prescribed rows of the former. The new path uses an ordered
scaled CSR merge. A validating pass counts exact output sizes; a second
pass writes three canonical outputs: the constrained linear system, a
compact matrix containing the original prescribed rows, and the ordered
free-to-prescribed couplings. The full unconstrained sparse union is never
allocated. Temporary film-adjusted left stiffness is released as soon as
the projected data has been written, before constructing the independent
right-hand operator.

The numeric merge is shared with the generic CSR linear combination:
coefficient multiplication and addition order, zero dropping, and finite
value checks are unchanged. Replaced Dirichlet rows are validated too.
The packed reaction-row indices follow increasing original row numbers
and use the same CSR row dot product and exact fallback. No public
option layout, linear tolerance or checkpoint format changes. The proof
checks 256 constraint masks at each of three scale choices, including
empty/free/fixed rows, one-sided terms, exact cancellation and a subnormal.
A separate control rejects an overflowing coefficient on a replaced row.

## Reproduce

Build the previous and candidate Release archives with the same compiler.
Run:

```bash
TOXAL_MIXED_PROFILE=mixed-mega verification/experiments/run_main_step_workspace.sh PREVIOUS_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY [LINUX_VA_CAP_MIB]
```

The largest test is a 9,437,184-element variable-capacity slab with 10⁸:1
conductivity contrast. The 4,718,592-element mixed test exercises static
and time-varying films, time-varying volumetric conductivity and capacity.
The optional limit is a Linux process virtual address-space cap, **not**
an RSS cap, and is specific to the reported solver case and environment.

## Uncapped observations

| Elements | Peak RSS previous → candidate (MiB) | Peak virtual previous → candidate (MiB) | CG iterations |
|---:|---:|---:|---:|
| 9,437,184 | 5,149.7 → 4,775.4 | 5,892.2 → 5,296.3 | 762 |
| 4,718,592 mixed | 2,907.7 → 2,682.9 | 3,253.8 → 2,992.7 | 534 |

The 9.44M solve saved 374.4 MiB peak RSS (7.3%) and about 596 MiB peak
virtual space. The mixed solve saved 224.8 MiB peak RSS (7.7%). Candidate
traces were bit-identical to the previous archives. On the 9.44M grid,
the direct wall-energy error was 1.41e-11 J and closure error 1.34e-11 J.
The 4.72M trace includes all fields and signed/CG ledgers. A 786,432-element
mixed negative fixture injected invalid conductivity at sample
3,145,728/3,145,728; both archives rejected it and emitted an identical
two-field prefix. All 52 CTest groups (486 unit cases) passed. These
single timings were recorded with other work running and are not a
speed claim.

With an equal **5,500 MiB** address-space cap the new 9.44M solve completed
and its 38,740,248-byte trace matched the uncapped run exactly. The previous
archive threw `std::bad_alloc` after a valid 25,826,832-byte prefix (two
fields). With an equal **3,100 MiB** cap on the 4.72M mixed solve the new
archive also completed exactly; the old archive stopped after the matched
13,046,592-byte two-field prefix. The raw capped metrics are in the
paired CSVs. To repeat both controls, set
`TOXAL_MIXED_PROFILE=mixed-mega TOXAL_MIXED_VA_CAP_MIB=3100` and pass
`5500` as the solver script's optional fourth argument.
