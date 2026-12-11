# Exact sparse row products: word-wise significand extraction

The exact CSR fallback accumulates finite products in 32-bit integer
limbs. The previous extractor read the rounded binary64 significand one
bit at a time. The replacement loads two adjacent limbs into a 64-bit
window and, for offsets 12 through 31, uses just the needed low bits of a
third limb. Word bounds zero-pad the high end, and the final mask selects
53 bits. The existing guard and sticky bits, ties-to-even increment,
overflow, subnormal and signed-zero handling are unchanged. The trigger
for exact arithmetic is unchanged, as are CG stopping criteria and
explicit residual certification.

The unit test compares the extractor with an independent single-bit
reader at every start position, including beyond the accumulator. A
separate reproducible witness checks 8,936 signed accumulator inputs
against independent exact Python fractions rounded to binary64; these
include all highest-bit positions, overflow/subnormal boundaries and
midpoint neighbors. Baseline, candidate and ASan/UBSan candidate agreed
bit-for-bit with the oracle.

The thermal performance comparison uses the 3D layered
`toxal_fvm_steady_warm_start_3d` fixture from the preceding profiling case.
It compares both revisions with the same witness source linked to each
Release static core. The witness hashes the binary64 values of every
cell temperature and signed face flux outside the timed calls, while
independently checking exact layer temperatures and net heat balance.
The replay runner, witness and per-process measurements are saved in
the recovery evidence. The warm solve presumes the prior field is already
available; it does not include its generation time. The reported RSS is
for the whole witness process including all solves.

## Measured result

Linux Release, GNU C++ 14.2, one pinned Xeon Platinum 8573C logical CPU,
512 MiB per-process address-space cap. Four matched alternating AB/BA
pairs at each size. A positive decrease is one minus the median of
candidate/baseline ratios; it need not match the ratio of medians.

| Cells | Seeded solve baseline → candidate medians (s) | Paired decrease | Faster pairs |
|---:|---:|---:|---:|
| 32,768 | 0.06157 → 0.05683 | 6.13% | 4/4 |
| 262,144 | 0.65698 → 0.63153 | 3.87% | 3/4 |
| 884,736 | 2.86331 → 2.58919 | 9.29% | 3/4 |

For 884,736 seeded cells, total CSR product time fell 19.42% in paired
median, and initial and final true-residual checks fell 29.80% and
32.95% respectively (both 4/4). Search-direction timings varied and
did not improve. The largest cold solve improved by 3.64% in paired
median (3/4); the intermediate-size cold timings were mixed. Largest
process RSS medians were 274,982 and 274,984 KiB. Iterations, field and
face fingerprints, convergence residuals, and independent thermal checks
matched throughout. Largest seeded residual 7.32423e-9, maximum
temperature error 5.90290e-9 K, net energy-rate defect 2.92684e-8 W.
636 unit tests and 78 CTest groups passed on Linux. This workload does
not establish a platform-wide speedup, long endurance, or native
Windows performance.
