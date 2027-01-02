# Steady Cartesian finite-volume signed load cancellation

Scope: 2D and 3D steady Cartesian native solvers, including the steady
temperature, prescribed outward-flux and convection boundary load arithmetic.
The transient assembly, step-load integration and energy ledgers are unchanged.

The steady cell right-hand side is the represented generated heat plus each
boundary contribution. A fixed-temperature or convection contribution is
the already represented conductance times the reference temperature; an outward
flux contributes the negative represented wall heat. Add these finite binary64
products to the existing signed exact dyadic accumulator and round the final sum
once. An interior cell with no boundary contribution needs only its represented
generated heat. Geometry and individual face construction/rounding are unchanged.

The final heat audit separately sums the published binary64 face rates and
represented source values, with their signs, in exact accumulators. Global
balance is computed from all signed terms, not the difference between two
separately rounded totals. Local balance likewise retains each signed source
and face rate separately. Out-of-range nonzero results that round to zero or
infinity are rejected. The signed audits describe the represented returned face
rates, not continuum discretization error. Ordinary CG convergence criteria,
matrix coefficients and solver limitations are unchanged; stable load assembly
does not certify the solution of an ill-conditioned linear system.

Reproduce with a native C++20 build of
`tests/verification/fvm_steady_cancellation_probe.cpp` against toxal_core, then
`python tests/verification/fvm_steady_cancellation_oracle.py <probe>`.
The independent Fraction oracle evaluates every ordered distinct anchor/positive/
negative boundary placement, seven powers of two and five source/anchor controls:
5,040 one-cell synthetic cases, temperature and four heat-audit outputs. No
laboratory measurements or full commercial qualification are implied.
