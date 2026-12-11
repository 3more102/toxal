# Exact allocation in the materialized CSR merge

The materialized `CsrMatrix::linear_combination` previously grew both
nonzero arrays as entries arrived. During geometric growth, new and old
buffers can overlap, and the remaining operator can retain capacity far
above its final count. This affects the transient thermal right-hand
operator and intermediate Robin-film additions, even though the
Dirichlet-projected left-hand operator already uses a count pass.

The first pass now validates and counts only finite, nonzero merged values.
Each payload array is reserved once before a second ordered merge writes
the result. Output row offsets reflect what the writing pass actually
emitted. Both passes use the existing walker; there is no reordering,
drop tolerance, sparse format change, or public layout/API change. An
additional scan trades memory for work. Zero scales and overlapping
cancellation do not lead to reservation of a larger structural union.

Unit cases compare 261 rectangular merges to independent dense arithmetic,
including empty rows, disjoint sparsity, negative/zero scales, exact
cancellation, and empty dimensions; they also cover subnormals and a late
finite-input overflow. The transient witness tests two evolved states
(three fields including the initial state) at conductivity contrast
10^8, measuring nodal temperature against an analytical field and
wall flux against a separately integrated gradient. A distinct mixed-film
case compares the complete field and diagnostic/CG ledger byte for byte.
The wrong-reference case omits a moving-reference source term required by
variable capacity; the independent physical field rejects the result even
when integrated balance is small. The invalid-conductivity control is
injected at the final endpoint quadrature sample and tests that no field
for that failed step is published.

## Reproduction

Build each checkout on Linux in Release with tests and examples enabled.
Then run the harness from the candidate checkout with the two checkout
paths and a new output directory:

```sh
verification/experiments/run_main_exact_reserve.sh \
  PREVIOUS_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY 8000
```

The optional final argument sets the per-process Linux virtual-address
limit in MiB for a differential success/rejection control. The harness
verifies that any published prefix from the rejected solve is valid.
RSS and virtual address space are different measures. The reproduction
does not certify Windows or prolonged endurance on the larger grid.

## Recorded run

Linux Release compared parent `50eef2c` with implementation `390c277`.
CTest passed 52/52; the unit executable reported 493/493 cases.
The high-contrast mesh contains 15,728,640 tetrahedra and 2,679,201 nodes
(128 × 128 × 160 boxes), 25% more tetrahedra than the prior 12,582,912 run.

| Build | Peak RSS (KiB) | Peak virtual address space (KiB) |
| --- | ---: | ---: |
| Parent | 6,583,516 | 8,555,192 |
| Exact reserve | 6,482,904 | 8,127,304 |

The observed reduction was 98.25 MiB resident and 417.86 MiB virtual.
Solver wall times were 316.48 s and 295.04 s respectively; these are single
runs, and the parent overlapped a build, so this is not a speedup estimate.
Both completed 933 CG iterations. The 64,300,824-byte field traces were
identical (SHA-256
`71b91ae29f19082fea0b7b95b7b490c9486b81d5fe07fcd999e51345a524c188`).
Maximum analytical temperature error was 6.18e-11 K, direct wall-flux
energy error 2.06e-11 J and integrated energy closure 1.09e-11 J.

The wrong-reference control reproduced a 13.14 K field error despite
a 5.33e-9 J balance residual on 786,432 tetrahedra. Its exact trace hash
was `65accfbf9f38126f970232b590e8b87d3d7a606d02f3bda3e59b425501e868e4`.

The 4,718,592-tetrahedron mixed-film run matched complete field and ledger
traces (SHA-256
`1ab29be9c3488e97d5794c0d282d4332b0e7a14ffc58980f0d097564c00517d9`),
with 534 CG iterations, maximum field error 7.62e-10 K and energy closure
4.37e-7 J. Peak virtual space dropped from 2,719,116 to 2,619,860 KiB;
peak RSS was effectively unchanged (2,261,880 vs. 2,259,612 KiB).
The fault at quadrature sample 3,145,728 rejected the endpoint and
published only the initial and first accepted fields, matching the parent
trace (SHA-256
`9aef9f11b4ab32525d66b10a2c14861d9d13ef594372e81e4bf3393535c9a60a`).

At a fixed 8,000 MiB Linux virtual-address limit, exact reserve produced the
same full trace and printed physical/CG summary again (peak virtual
8,127,304 KiB; peak resident 6,482,772 KiB).
The parent rejected with `std::bad_alloc` at the same limit after the
initial field and the first evolved field. Its 42,867,216-byte prefix
matched the candidate exactly (SHA-256
`6ae12ebb530865b8cd579432291910df5acb1f403d07ba726e87a053dd6c053f`).
