# Canonical CSR assembly from triplets

`CsrMatrix::from_triplets` accepts triplets in any order. It validates indices
and finite values before assembly. Already row/column-ordered records are
consumed directly. For other inputs, a counting pass groups input indices by
row, then each row's indices are sorted by column and original position. The
CSR is assembled by folding each duplicate group in the caller's original
order, checking every partial sum for overflow and applying the existing drop
tolerance to the final coefficient. Empty rows and sorted columns are
preserved. No per-entry tree nodes are allocated.

For ordered data the additional work is linear and no triplet-index buffer is
needed. Otherwise temporary memory is linear in the number of triplets and rows;
sorting work is bounded by the sum of the per-row sorts. The existing
row-streaming builders still make sense when an application can produce one row
at a time without storing a full triplet list.

## Verification

```sh
ctest --test-dir build -R toxal_csr_triplet_assembly
build/toxal_csr_triplet_assembly_reference ordered scale
build/toxal_csr_triplet_assembly_reference scrambled scale
```

The seven-point 3D stencil witness verifies every matrix-vector result against
independently evaluated neighbors and checks the nonzero count and canonical
matrix fingerprint. It includes duplicate diagonal contributions and complete
cancellation at a different coordinate. The unit suite separately checks
order-sensitive rounding, empty rows, dropping and intermediate overflow.

Matched Linux Release measurements on 262,144 unknowns, 2,596,864 input
triplets and 1,810,432 output coefficients produced the same fingerprint
`1ca165dc51e95b35` before and after, for both input orders. On Intel Xeon
Platinum 8573C and GCC 14.2, four alternating pairs on one pinned logical CPU:

| Input order | Median assembly time, before → after | Median process peak RSS, before → after |
| --- | --- | --- |
| Ordered | 0.367 → 0.052 s | 236,928 → 97,016 KiB |
| Scrambled | 0.430 → 0.128 s | 236,924 → 115,302 KiB |

Only CSR assembly is timed. Peak RSS includes the input and oracle. The
scrambled candidate also passed under a 160 MiB virtual address cap where
the baseline failed with `std::bad_alloc`. This single structured witness
does not establish performance for all sparse matrices or for full solves.
