# Why the CG finite-residual scan was not fused

Candidate: use the ordinary nonnegative sum of squared residual entries
also as the finite-input check. A normal sum implies finite entries.
A nonfinite sum is ambiguous, so the candidate explicitly checks the
input before using the scaled Euclidean norm; a finite vector can have
an overflowing sum of squares or even an unrepresentable norm. A
subnormal or zero sum uses the pre-existing scaled reduction without
an extra finite scan. Solution validation and the independently
recomputed true-residual acceptance gates are unchanged.

The isolated vector kernel improved by **29.3%–33.8%** on three sizes
from 115,248 to 3,451,008 entries; norms were bitwise identical. But on
four AB/BA pairs of the six-step 663,552-tetrahedron thermal tensor
case (115,248 free DOFs), a Release archive with only the candidate CG
object changed was **slower in every pair**. Median solve time was
11.773 s baseline versus 12.872 s candidate, 9.34% slower in this sample. The
numeric temperature/energy witnesses, CG iteration counts and
residuals remained identical. The material phase also varied (3.93 s vs 4.25 s median) even though
that source was unchanged. The paired data do not pin the difference
on the norm code; they also do not demonstrate a solver speedup.

All timings are on the same Linux GCC 14.2 / Intel Xeon Platinum
8370C session, CPU 8 pinned, with a 1 GiB virtual limit on the
thermal solves. Operator assembly is included in the solve metric,
not the isolated norm timing. No production source was changed by
the result of this ablation.

[Paired thermal measurements](../../docs/verification/cg-finite-norm/paired-thermal.csv)
and [isolated norm measurements](../../docs/verification/cg-finite-norm/norm-only.csv).

## Reproduce the rejected candidate

Use an isolated checkout. Keep the original archive before applying
the zero-context patch and compile both versions with the same flags.
The patch adds two focused tests, including exact agreement across
binary64 exponent scales and negative inputs (both infinities and NaN).
The unpatched checkout remains the working default.

```sh
git apply --unidiff-zero verification/experiments/cg-finite-norm-candidate.diff
# Build and validate with the normal Release CMake and CTest commands.
c++ -O3 -DNDEBUG -std=c++20 verification/experiments/bench_finite_residual_norm.cpp -o norm-bench
taskset -c 8 ./norm-bench
```

For the exact matched thermal trial, replace only the
`conjugate_gradient.cpp.o` archive member with the object built from
the patched source. Link
`verification/experiments/verify_adaptive_space_time_tensor.cpp`
separately against the original and modified Release archives; run
each as `48 full fixed-profile ic0` under the same cap. Keep the
paired order and complete output, including slow samples.

Candidate Release validation: 664 unit tests and 127 CTest groups.
After restoring the original three files, the default build passed
662 unit tests and all 127 groups again.
