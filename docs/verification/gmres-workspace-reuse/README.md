# Restarted GMRES: reused storage, matched numerical results

GMRES now reuses its Arnoldi basis, Hessenberg/rotation storage and a single
matrix-product workspace across restarts. The residual is recalculated in
place from the floating-point matrix–vector product; the unpreconditioned
true residual acceptance criterion is unchanged. The identity
preconditioner references the existing basis directly. Right Jacobi
reapplies the same fixed diagonal into a single buffer, including when
assembling the accepted correction, instead of retaining a second full
basis. Both modified-Gram–Schmidt passes and the correction summation order
are unchanged. A shorter last cycle explicitly uses only its active
columns. No API, stopping-tolerance, or default-preconditioner change.

## Matched benchmark

Construct the same row-dependent, nonsymmetric five-point stencil on both
executables with GCC 14.2 Release. The manufactured solution and residual
oracle independently evaluate the stencil without calling the CSR matvec.
Both builds use the same core and witness; only the GMRES translation unit
comes from the original or candidate source. The harness alternates AB and
BA on one pinned logical CPU (Intel Xeon Platinum 8573C, Linux). For every
pair it requires bitwise equality of solution, true residual, iteration
count, termination state and messages, including an exact initial guess and
a 13-iteration cap. Measurement times include the timed solves only, not
the separate cap controls and assembly. Large allocations are requests of
at least one mesh-sized double vector, not a resident-memory proxy.

| Unknowns | Restart | Samples | Preconditioner | Median paired solver time change | Large allocations per solve |
|---:|---:|---:|---|---:|---:|
| 65,536 | 12 | 8 | None | −6.62% | 230 → 17 |
| 65,536 | 12 | 8 | Jacobi | −5.64% | 232 → 20 |
| 147,456 | 12 | 8 | None | −12.61% | 239 → 17 |
| 147,456 | 12 | 8 | Jacobi | −10.80% | 238 → 20 |

At 147,456 unknowns with restart 12, the complete solves took 40 Arnoldi
steps with no preconditioner and 39 with Jacobi. The largest differences
from the manufactured exact field were 2.029e-11 and 3.149e-11,
respectively, with independent residuals no larger than 6.18e-9.
Whole-process peak RSS at restart 12 was effectively unchanged (median
88,900 KiB for both versions on the larger grid). Assembly and both
modes are included in the RSS measurement, so this is not a claim of
lower peak memory for that configuration. Neither time nor memory results
are asserted for optical workloads, CG, or every matrix.

For an out-of-tree Release static core, compile the driver against the candidate
and the previous GMRES implementation (the rest of the core remains identical):

```bash
git show 331dca48d5198ea22288f096c50e48289dab25f9:src/linalg/gmres.cpp > /tmp/gmres-before.cpp
for code in /tmp/gmres-before.cpp src/linalg/gmres.cpp; do
  label=candidate; [[ "$code" != /tmp/gmres-before.cpp ]] || label=baseline
  c++ -O3 -DNDEBUG -std=c++20 -Iinclude -Isrc/linalg \
    verification/experiments/verify_gmres_workspace.cpp "$code" \
    /path/to/build/libtoxal_core.a -o "/tmp/gmres-$label"
done
python3 verification/experiments/compare_gmres_workspace.py \
  /tmp/gmres-baseline /tmp/gmres-candidate /tmp/new-gmres-results \
  --cpu 0 --side 384 --restart 12 --pairs 8 --repeats 6
```

The test suite was Linux Release, 565 unit cases and all 18 configured
CTest groups. Ten focused GMRES unit cases also passed with ASan/UBSan
on the solver and test translation units (leak checking disabled). No
native Windows run was made.

A separate restart-48 stress at the same 147,456 unknowns (six alternating
pairs with three timed solves per mode) deliberately reserves more basis
storage. Whole-process median peak RSS from wait4 was **140,020 → 88,898
KiB (36.5% lower)**, including assembly and both preconditioner modes.
The paired solve-time medians improved 15.31% without preconditioning
and 10.93% with Jacobi, 6/6 wins in each mode. Allocations of at least one
full vector went 218→53 and 220→56 per solve. Success took 38 Arnoldi
steps in both modes; while it did not reach the restart, it exercised
the full storage reservation. Result and forced-cap byte traces again
matched exactly. This is a workload-specific memory improvement, not a
different convergence rate. To reproduce, use the command above with
`--restart 48 --pairs 6 --repeats 3` and a fresh output directory.
