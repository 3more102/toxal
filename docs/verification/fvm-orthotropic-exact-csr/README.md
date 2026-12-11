# Requalify exact sparse arithmetic on graded orthotropic conduction

This verification uses the mixed-wall layered witness, not the seeded
uniform-grid benchmark used to select the optimizations. It uses
rectilinear graded cells, two materials with all three diagonal
conductivities distinct, Dirichlet/convective/flux walls, and an
independently computed affine piecewise temperature and signed flux on
every face. The solver must satisfy its true-residual tolerance as well
as the independent temperature, power and conservation checks.

Use `toxal_fvm_layered_orthotropic_heat_3d 48 mg --fingerprint --profile`
to report CG time, setup and preconditioner time, and time/call count
pairs for initial, direction and true-residual matrix products. Timing
is opt-in. The terminal-failure control verifies no convergence and no
published face heat rates with an iteration cap of one. Linux Release
includes profiled geometric multigrid, IC(0) and capped CTest witnesses.

## Reproduction

Build Release static cores for the revision before both exact arithmetic
changes and the candidate revision. Use the **same candidate witness
source and public headers** to link each executable to its respective
core. Run from an empty directory on Linux:

```sh
taskset -c <one-logical-cpu> python3 <checkout>/verification/experiments/compare_fvm_orthotropic_exact_csr.py ./before ./after
```

The runner records 4 alternating pairs each at 48³, 72³ and 96³ cells,
plus 2 at 112³ cells (a scale check, not a strong performance sample),
true residual, directional flux errors, numerical fingerprints, and per
process peak RSS under a 512 MiB virtual address-space cap. Profile
time and RSS are excluded from numerical equivalence. IC(0), profiling
on/off, invalid flags and capped output have separate controls.

## Measured result

Compared baseline `a73175a` to the candidate core `b621f4e`; the latter
contains both exact CSR changes. GNU C++ 14.2 Linux Release, one logical
Xeon Platinum 8573C CPU, 512 MiB virtual cap per process. The paired
decrease is one minus the median candidate-to-baseline ratio, not a sum
of the gains measured in separate earlier batches.

| Cells | End-to-end medians before → after (s) | Paired decrease | Faster pairs | Final true-residual product decrease |
|---:|---:|---:|---:|---:|
| 110,592 | 0.752 → 0.713 | 12.12% | 3/4 | 49.25% |
| 373,248 | 2.402 → 2.370 | 2.71% | 3/4 | 50.47% |
| 884,736 | 7.101 → 6.213 | 11.59% | 4/4 | 50.40% |
| 1,404,928 | 12.729 → 11.531 | 9.33% | 2/2 | 49.63% |

At the new largest case the final matrix product took 1.738 s → 0.877 s
(medians), process RSS medians were 360,006 → 359,984 KiB, and both
revisions reached the same numerical result in 114 iterations. Maximum
temperature error was 1.23430e-9 K, maximum directional face-rate error
4.91788e-12 W and absolute net balance defect 2.00726e-11 W. Fingerprints
and all recorded non-time data matched on every scale, and IC(0) and the
one-iteration failure controls matched with profiling on/off. No general
speedup is inferred from the two large-scale pairs; preconditioner and
other stage times are workload and run dependent. Linux passed 637 unit
cases and 81 CTest groups. No hour-long run or native Windows build was
performed here.
