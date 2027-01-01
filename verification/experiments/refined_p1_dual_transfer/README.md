# P1 refinement transfer: midpoint preservation and dual nodal loads

The historical 2D uniform and 3D uniform/local P1 refinement interpolators
computed the midpoint as half(a)+half(b), prematurely rounding both
terms. Actual parent source control: a constant smallest-positive
binary64 field remained nonzero at the coarse nodes but became zero
at every newly inserted midpoint (2D: 5 zeros, 3D uniform: 19 zeros,
3D adaptive: 6 zeros). The new std::midpoint operation avoids this
premature rounding for both the physical coordinates and P1 values.
The existing mesh validation and topology are unchanged.

For fine nodal loads f, the new dual restriction is P^T f, with P the
real algebraic P1 interpolation: old vertices inject, each edge midpoint
has weights 1/2 at the two endpoints. This is not a temperature
restriction, inverse interpolation, or a PDE solution. It gives the
exact real identity <P u, f> = <u, P^T f> and conservation of the sum
of loads because P maps the constant-one vector to constant one.

The implementation builds compact two-entry-per-edge CSR incidence,
validates distinct non-loop edges and finite data, then uses existing
exact signed dyadic products per coarse node and rounds once. A half
of a smallest-positive binary64 load is represented exactly internally;
two such contributions can recover a representable result. Opposite
large signed terms can cancel before rounding. A truly overflowing
rounded coarse result is rejected. FE_TONEAREST is required. The
individually rounded binary64 outputs need not have an exactly equal
total or exactly satisfy the real virtual-work identity; in particular
a subnormal load split between two endpoints may round to zero at
both. The new API is a transpose of the real interpolation weights,
not the transpose of nonlinear floating-point rounding.

Complexity is O(N+E) storage (N old nodes, E edges), plus local
adjacency sorts to detect repeated edges. One fixed-sized exact
accumulator pair is used per row, avoiding a dense prolongation matrix
or per-node big integer storage. Both ordinary and extreme tests use
actual refinement metadata, not an assumed uniform grid connectivity.

Reproduce:
    bash verification/experiments/refined_p1_dual_transfer/run.sh /tmp/p1-transfer-O2 O2
    bash verification/experiments/refined_p1_dual_transfer/run.sh /tmp/p1-transfer-O1 O1

The independent Python Fraction reference derives P and P^T from the
actual parent-edge map, checks exact real adjoint and conservation
identities, and compares every individually rounded component (zero sign
equivalent). It tests near-subnormal and very large finite coefficients.
The separate benchmark compares sparse exact restriction with an
unvalidated direct scatter on ordinary dyadic data only; it is not an
old API baseline or a speedup claim. No continuum, hardware, or
physical measurement claims.

Actual O2 mathematical evidence: 180 refinement cases, 4200
exact-rounded component matches, 180 real rational adjoint identities
and 180 conservation identities. Baseline and corrected controls are
included in data/. A separate synthetic sparse benchmark (2 edges per
node) compared all results against direct scatter for ordinary exactly
representable sums. The median exact/scatter costs were 0.419/0.00359 ms
(1000 nodes), 12.594/0.0594 ms (10000), and 211.653/1.398 ms
(100000 nodes); the robust method is slower and validates the map,
which the scatter does not. These are shared-host timings, not a
universal performance assertion or an old implementation regression.
