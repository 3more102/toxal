# Reuse the BiCGSTAB iteration workspace

The unpreconditioned solver used to copy the identity preconditioner output,
allocate new work vectors per step, and copy the previous matrix-vector
product. The array holding the previous product is dead once the new search
direction is formed, so the same storage can hold the next product.
A separate product and intermediate residual stay live until the stabilization
update. Jacobi alone uses two preconditioner-output buffers, so both inputs
stay live for the combined update. A true residual is only evaluated after
the relevant products are no longer required; it overwrites the residual
buffer via the existing CSR row kernel. CG uses the same private kernel as
before under a shared internal access helper. Public interfaces, operation
order, convergence checks and breakdown semantics are unchanged.

## Numerical and allocation verification

Independent nonsymmetric five-point stencil with varying diagonal, a
manufactured solution, a nonzero initial guess, identity and Jacobi
preconditioning, exact-initial-guess exit, and insufficient-iteration control.
Each variant repeats 20 measured successful solves per mode and per pair.
A trace contains binary64 results including solution, status, iteration counts,
and residual norms; each pair and each same-size rerun matched bit for bit.
The 147,456-unknown case had maximum component error 8.12e-11 and an
independent residual norm no larger than 4.96e-9. The 65,536-unknown case
had maximum component error 3.21e-11 and independent residual norm below
3.43e-9. The cap control is checked for an explicit nonconverging exit, not
used to claim an independently certified residual at the cap.

The benchmark counts allocation requests of at least one dense vector's bytes,
not simultaneously live allocation or process memory. Timed intervals are
only the successful solver calls, excluding assembly, fixture verification
and trace output. Comparison baseline: `8daf92cf67d2e1348673db29de55036a089933b4`,
same optimized compiler configuration and logical CPU, eight alternating
AB/BA pairs at each size.

| Unknowns | Mode | Large allocations per solve | Median paired wall-time change | Wins |
| ---: | --- | ---: | ---: | ---: |
| 65,536 | Identity | 111 → 7 | −10.41% | 8/8 |
| 65,536 | Jacobi | 108 → 10 | −7.01% | 8/8 |
| 147,456 | Identity | 106 → 7 | −10.99% | 8/8 |
| 147,456 | Jacobi | 110 → 10 | −9.01% | 8/8 |

Whole-process peak RSS includes matrix assembly. At 147,456 unknowns, median
88,896 → 88,900 KiB; at 65,536 both medians were 41,196 KiB. No meaningful
peak-RSS reduction was demonstrated. The timing is limited to these synthetic
nonsymmetric systems and does not measure thermal CG, a production CFD case,
or large-mesh endurance.

## Reproduction

Build the same Release static core on the baseline and current checkouts.
Link the same verification source against each separately:

```sh
for variant in baseline candidate; do
  # Set BASELINE and CANDIDATE to the matching build directory first.
  if [ "$variant" = baseline ]; then lib="$BASELINE"; else lib="$CANDIDATE"; fi
  c++ -O3 -DNDEBUG -std=c++20 -Iinclude \
    verification/experiments/verify_bicgstab_workspace.cpp \
    "$lib/libtoxal_core.a" -o "$variant"
done
python3 verification/experiments/compare_bicgstab_workspace.py \
  ./baseline ./candidate ab-output --side 384 --repeats 20 --pairs 8
```

Raw paired trial metrics: [147,456](147456.json), [65,536](65536.json).
Regression counts: [Release tests](release-tests.txt).

The focused 2,304-unknown nonsymmetric test passed ASan+UBSan; leak detection
was disabled and was not tested. The independent CG numerical trace remained
byte-identical at 16,384 unknowns across identity, Jacobi and IC(0), including
initial-guess convergence and iteration-cap controls. Its SHA-256 is
`763c24e4f455ab1999fb0cb28aa105639d2aa4c3b3137ce8bd5ef4a207568a62`.
