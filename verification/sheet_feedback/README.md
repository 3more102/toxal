# Affine electrothermal sheet verification

The standard CLI keeps its cached fixed-point iteration. Use
`toxal-pcb board.pcb1 --affine` for one coupled system with the same SI
input, JSON fields and temperature range. The flag is mutually exclusive
with `--rebuild`.

## Discrete model and admission

For prescribed trace currents and linear resistivity, write each cell's
Joule load as a constant at ambient plus a slope times the cell temperature
rise. Each interval's slope is `I² R20 α`. The coupled matrix is the
passive thermal operator A minus a diagonal of summed cell slopes.
Components contribute only to the constant load. Solve for temperature
rise with IC(0) preconditioned CG, then re-evaluate the **original**
unshifted operator and every Joule interval. The published residual is
the physical coupled residual. The history therefore has one element
for an accepted affine result.

The shifted matrix B is symmetric with nonpositive off-diagonals. The
code searches for positive weights w such that Bw is strictly positive,
starting from ones and trying up to 128 damped Jacobi updates. An existing
outward-rounded CSR certificate verifies a positive diagonal lower bound
using those weights before CG. Equivalently, scaling B on both sides by
diag(w) gives a strictly diagonally dominant matrix with positive diagonal.
A cell may have feedback greater than its own sink when neighbours
provide adequate lateral conduction. Failure to find a witness stops
the affine solve. This sufficient test can reject some stable cases.
The certificate concerns the represented matrix only. Heat balance,
the coupled residual and the 300 °C model cutoff remain separate gates.

This screening model assumes a through-thickness isothermal sheet,
imposed currents, temperature-independent thermal properties and
linear resistivity. It does not solve the electrical network, current
redistribution or transient runaway.

## Paired verification

The public fixture generator spans five meshes from 1 × 2 to 48 × 32,
two cooling coefficients (18 and 30 W/m²/K), two resistivity slopes
(0.002 and 0.00393 /K), three nominal cold rises (12, 40 and 70 K at
20 W/m²/K) and two profiles. One trace crosses each row along x.
Uniform rows admit a scalar closed form. For the step profile, the second
half has half current. Width integration reduces these x-invariant
discrete equations to a tridiagonal row problem solved independently
by elimination in Python. The step check verifies the discrete solution,
without claiming convergence to a continuum solution.

All 120 distinct deterministic cases passed both methods (240 solver
runs). The same mesh and inputs were used for each pair, alternating
execution order. Each row in [results.csv](results.csv) records a deck
digest, input factors, reference, measured values, CG iterations,
residual history, CPU and wall time, and OS peak RSS. No random seed
was used. Acceptance requires every temperature within 2e-6 K, total
power within 1e-7 W, a residual at most 1e-15 + 1e-10 P W and absolute
balance at most 1e-13 + 1e-8 P W, where P is the total input in watts.

| Metric across 120 cases | Cached iteration | Affine |
|---|---:|---:|
| Maximum absolute temperature error (K) | 3.119e-7 | 6.725e-10 |
| Maximum absolute power imbalance (W) | 9.038e-9 | 4.874e-13 |
| Total CG iterations | 17,444 | 2,907 |
| Total child CPU time (s) | 3.131 | 1.886 |
| Total wall time (s) | 3.613 | 2.326 |
| Largest child peak RSS (KiB) | 13,056 | 13,056 |

Single Linux run with concurrent builds. Timing includes CLI startup,
parsing and JSON output. The Linux wait4 high-water mark can include
launcher memory. These observations depend on the host and do not
predict performance on other boards.

The separate two-layer demo used 261 CG iterations in 10 fixed-point
steps versus 45 in one affine step. Peaks were 105.6738643924 and
105.6738643973 °C respectively. The default mode's output matched the
base binary byte for byte. The single-cell high-feedback regression
reaches the 80-step cap in the base implementation. The affine
temperature of 264.7483337164 °C agrees with the scalar solution.
The regression suite also rejects a two-cell unstable thermal mode with
positive diagonal entries.

## Reproduction

Linux, GCC 14.2.0 (-O3 -DNDEBUG, C++20), Python 3.12.16. Run from the
repository root. The verification driver requires Python 3.10+ on Linux
and overwrites its CSV.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_EXAMPLES=ON
cmake --build build --target toxal-pcb
python3 examples/pcb_sheet/test.py build/toxal-pcb
python3 verification/sheet_feedback/audit.py build/toxal-pcb
```

The sweep used the Release linalg objects linked to the updated CLI.
Local implementation commit `2bde42ee2a294718b2cb11218c0a9a2fe93d24f2`
has tree `0a3301f8718cdecac5051354f9ef5af12e96ca38` on base
`7873e39bf8dc81e38c58fd595e79c7291ac774e1`. The source commit in the
CSV refers to that local implementation before integration. The corresponding
GitHub implementation is [4114f53](https://github.com/3more102/toxal/commit/4114f53e313fc43b5da7071bb643fb7f89c91244).
The subsequent token validation changes are described in the
[exchange specification](../../examples/pcb_sheet/README.md).
The Git blob for `examples/pcb_sheet/main.cpp` is
`1882043daf3eeec0a7864519a0f24493f45f6553`, SHA-256
`a3f8b7d9c16e5a9ff43e8b699fa7da71c55e644d99c308d087dd23219f4214ea`.

The 10 CLI regression tests passed on the Release build and under
AddressSanitizer with UndefinedBehaviorSanitizer. The test executable
instrumented the CLI, CSR matrix, CG, IC(0) and goal certificate sources.
LeakSanitizer aborted under the runner's process tracing, so leak
detection remains unverified. The sanitizer run used the following
commands after the Release build.

```sh
g++ -std=c++20 -O1 -g -fno-pie -no-pie -fsanitize=address,undefined \
  -fno-omit-frame-pointer -Iinclude examples/pcb_sheet/main.cpp \
  src/linalg/csr_matrix.cpp src/linalg/conjugate_gradient.cpp \
  src/linalg/incomplete_cholesky.cpp src/linalg/csr_goal_certificate.cpp \
  build/libtoxal_core.a -o build/sheet-sanitize
ASAN_OPTIONS=detect_leaks=0 UBSAN_OPTIONS=halt_on_error=1 \
  python3 examples/pcb_sheet/test.py build/sheet-sanitize
```

## Exchange parser follow-up

The original formatted extractions accepted merged tokens such as
`.04.03`, `1+1`, `20CORE` and `1POWER`. They also admitted a nonzero
`1e-4000` load as zero and a count of `1.000000000000000000001` as one.
The complete-token parser rejected these inputs and preserved exact
integer decimal and exponent forms. All 13 updated tests passed on
Release and under the same ASan and UBSan setup. All 240 archived
runs reproduced their peaks, maximum errors, power metrics, iteration
counts and coupled residual histories exactly after this change.
The updated CLI source SHA-256 is
`109aa41bb0db57475feb633998cab1141577433e11c65b48709f66c8afae5e33`.
