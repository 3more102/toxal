# G6T09 — grounded/passive graph parameter identification from steady observations

For supplied field x and load q at each experiment, each node balance is linear in edge conductances g and designated sink conductances s. Stack these equations across experiments. Unknown columns are the listed edges (independent even if parallel) followed by listed sink nodes; undeclared sinks are exactly absent. The inverse problem solves unweighted least squares after column equilibration. It does not require a forward simulated field and does not claim that observations are real measurements.

## Exact rank witness

Every finite binary64 observation is a dyadic rational. Its denominator is a power of 2, invertible modulo either odd prime 2147483647 or 1000000007. The algorithm forms each exact field difference modulo the prime, without first rounding the difference, and performs modular elimination. A full-rank minor in either prime field is necessarily nonzero over the rationals. Rank failure in both fields is **not** proof of rank deficiency, so the result abstains; a test constructs this case deliberately. A separate test makes the first prime insufficient and the second successful.

The numerical solve uses column-pivoted Householder QR with long-double intermediates, separate numerical pivot threshold, an observed infinity-norm condition of the equilibrated triangular factor, and an observed componentwise residual of the exported coefficients against original data. Negative fitted coefficients, nonrepresentable arithmetic, rank uncertainty and budgets withhold all parameters. No positivity projection conceals negative estimates. The observed condition and residual are not rigorous forward-error bounds, noise statistics or uncertainty intervals. Errors in the measured fields change the design matrix and are not modeled. Fixed input rank witness is not evidence of real-world identifiability under noise.

## Reproduction

Run `bash verification/experiments/passive_graph_identification/run.sh . /tmp/g6t09 O2` with C++20, NumPy and SciPy. Native inverse identification cases vary topology, node count, rank/excitation, deliberate inconsistency and active coefficients, and common power-of-two observation scale. Independent Python solves rank and consistent parameters by exact rational elimination on all cases and cross-checks via dense SVD least squares. Explicit native controls exercise subnormals, finite-field rank false negatives, near dependence and work withholding. Work count is deterministic coarse matrix-operation accounting, not actual CPU time.
