# Compact IC(0) apply: controlled comparison

This experiment addresses repeated application of a fixed factor, not sparse
matrix assembly, IC setup, convergence, end-to-end thermal simulation time,
or accuracy of a continuum model. Each process builds the same symmetric
positive definite seven-point finite-difference matrix on a cube with open
boundaries, chooses the production compact-factor dispatch and performs one
untimed warm-up. A monotonic clock measures only the subsequent applications.
Peak resident memory, if reported, covers the entire process including setup.

**Numerical check.** The diagonal is 6.25. Each interior row has couplings of
−0.5, −0.75 and −1 in each of its positive/negative coordinate directions.
This matrix is strictly diagonally dominant. Because none of a row's
predecessors share an edge, IC(0)'s off-diagonal intersection term vanishes.
The independent checker therefore constructs each lower entry as
`L[i,j] = A[i,j]/L[j,j]` and the pivot as the square root of the diagonal
minus the sum of squared lower entries. It forms `L*(L^T*x)` independently
and checks its maximum absolute difference from the prescribed right-hand
side (bounded in magnitude by one). This checks the preconditioner's target
operator, which is generally *not* A. A word-wise digest over the binary64
result detects field differences between executions; it does not replace the
residual check. Tests separately cover width selection, aliasing and errors.

**Reproduce.** Let `BASE` refer to an unmodified baseline checkout and `CAND`
to the candidate checkout. The driver source is always taken from the candidate,
but compiled against each checkout's own headers, matrix and dispatcher:

```sh
export BASE=/path/to/baseline CAND=/path/to/candidate
out=$(mktemp -d)
for spec in "a:$BASE" "b:$CAND"; do
  label=${spec%%:*}; src=${spec#*:}
  c++ -std=c++20 -O3 -DNDEBUG -fPIC -I"$src/include" -I"$src/src/linalg" \
    "$CAND/verification/experiments/benchmark_ic0_apply.cpp" \
    "$src/src/linalg/csr_matrix.cpp" "$src/src/linalg/ic0_apply_dispatch.cpp" \
    -o "$out/$label" || exit 1
done
python3 "$CAND/verification/experiments/compare_ic0_apply.py" \
  "$out/a" "$out/b" --side 64 --repeats 40 --pairs 8 > ic0-ab.json
```

On Linux pass `--cpu N` for an allowed, otherwise idle CPU. Eight consecutive
paired comparisons alternate A/B then B/A to balance order bias. Report
individual paired ratios, the median and number of pairs improved. Repeat
on other machines or mesh patterns before extrapolating.

For the traffic-reduction candidate (elide the RHS copy; retain the solved
backward component in a scalar rather than reloading it for every lower entry), the decision rule before measuring is: keep a
production change only if two independent eight-pair runs at side 64 each
show at least seven faster pairs, median time at least 3% lower, passing
numerical checks and no observed regression in focused correctness tests.
This pragmatic noise margin is not a formal confidence interval. A missed
gate is an inconclusive or negative result, not a reason to cherry-pick a
different size. Record raw runs either way.

## Recorded experiment: 2026-12-08

Base: `607d831eb9b425933f4dab62ba8f551f5a9f7e46`. Intel Xeon Platinum
8573C (cloud Linux 6.18.64 x86-64, one pinned logical CPU, CPU 6), GNU C++
14.2.0, C++20, `-O3 -DNDEBUG -fPIC`. Both binaries selected 32-bit indices
and x86 FMA. No concurrent 30M-element solver or production compilation.
Maximum process RSS includes constructing and destroying the input triplets
and forming the factor, so it is not a measurement of factor storage alone.

| Series | Baseline median, 40 applies (s) | Candidate median (s) | Median *paired* change | Faster pairs |
|---|---:|---:|---:|---:|
| [1](../../docs/verification/ic0-apply-ab/series1.json) | 0.211905 | 0.184350 | −13.21% | 7/8 |
| [2](../../docs/verification/ic0-apply-ab/series2.json) | 0.216892 | 0.180281 | −16.42% | 8/8 |

The 262,144-entry output digest was `89de3abc717f5601` for all 32
processes. The independent factor-equation maximum absolute residual was
`8.881784197001252e-16` throughout. Both variants peaked at 199,848 KiB.
One candidate trial was 38.9% slower than its match. It is included in
the table and raw observations. No universal speedup, peak-memory reduction
or end-to-end thermal acceleration is claimed from these samples.

**Verification.** A fresh CMake/Ninja Release build (73 actions to link
`toxal_core`) passed all [27 focused production regression
cases](../../docs/verification/ic0-apply-ab/focused-tests.txt), including a
tetrahedral diffusion solve, transient heat histories, both compact/native
dispatch widths and overflow reporting. Built and ran directly with:

```sh
cmake -S . -B build-ic0 -DCMAKE_BUILD_TYPE=Release -G Ninja \
  -DTOXAL_BUILD_TESTS=ON -DTOXAL_BUILD_EXAMPLES=OFF
cmake --build build-ic0 --target toxal_core -j1
c++ -std=c++20 -O3 -DNDEBUG -Iinclude tests/test_main.cpp \
  tests/test_incomplete_cholesky.cpp tests/test_conjugate_gradient.cpp \
  build-ic0/libtoxal_core.a -o build-ic0/ic0-focused
build-ic0/ic0-focused

c++ -std=c++20 -O1 -g1 -fsanitize=address,undefined -fno-omit-frame-pointer \
  -Iinclude -Isrc/linalg verification/experiments/benchmark_ic0_apply.cpp \
  src/linalg/csr_matrix.cpp src/linalg/ic0_apply_dispatch.cpp -o build-ic0/ic0-asan
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 \
  build-ic0/ic0-asan 20 3
```

The [ASan+UBSan run](../../docs/verification/ic0-apply-ab/sanitizer-result.json)
passed three applications on 8,000 DOF with no diagnostics and maximum
residual 6.66e-16. LeakSanitizer's separate leak-detection pass could not run
under the traced sandbox; leaks were **not** checked.

### End-to-end thermal control

The two Release archives were linked separately against the same manufactured
3D transient witness. The mesh had 786,432 tetrahedra, with variable capacity,
two accepted steps per process, and the original early release policy on both
versions. Each executable warmed up once; four measured pairs alternated AB/BA
on the same logical CPU and host under the same 1 GiB virtual limit. The
script is `run_ic0_thermal_comparison.sh`; raw paired results and numerical
gates are in `docs/verification/ic0-apply-ab/thermal-*.{json,txt}`.

All measured fields and ledgers matched byte-for-byte. Paired median time
reduction was **9.09% for the complete two-step witness** and **13.42% for
its IC(0) application phase**. Peak reported RSS was effectively unchanged:
200,308 KiB maximum for either version. The sample has only four pairs,
with visible timing variation; it does not predict 30M-cell speed or
commercial performance. The 30M scale proof was obtained using the
original solver, before this optimization.

### Full Release regression

The [complete C++ unit/regression executable](../../docs/verification/ic0-apply-ab/full-unit-suite.txt)
also passed: **545 tests, zero failures**, 10.56 s under CTest in this Release
build. The 27 focused tests are already included in the 545. Reproduction:
`cmake --build build-ic0 --target toxal_tests -j1`, then
`ctest --test-dir build-ic0 -R '^toxal_unit_tests$' --output-on-failure`.
This was not a run of every separate CLI/package integration target.
