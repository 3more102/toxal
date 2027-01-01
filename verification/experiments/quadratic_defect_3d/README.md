# Hierarchical P2-P1 tetrahedral discrepancy

For vertex discrepancies d_i and midpoint surpluses e_ij relative to
the linearly interpolated vertex discrepancies, define

    p(lambda) = sum d_i lambda_i + 4 sum_(i<j) e_ij lambda_i lambda_j.

A global edge is keyed by its sorted endpoint IDs; shared edge/vertex
coefficients make this field continuous across a conforming mesh. This
can represent a P2-enriched field minus a P1 field, but the implementation
does not solve a P2 PDE, estimate the unknown exact solution, or certify a
continuum error bound.

The degree-two Bernstein coefficients are B_ii=d_i,
B_ij=(d_i+d_j)/2+2e_ij. Integrating B products over each tetrahedron
uses the exact normalised polynomial moments
6*product(alpha_i!)/(3+sum(alpha_i))!, with factors 2 for each off-diagonal
Bernstein basis. The gradient is affine and its squared norm is
V/20*(sum |g_i|^2+|sum g_i|^2). Its linear component is centered on d_0
before multiplication by the physical shape gradients to avoid fictitious
gradients caused by a constant offset.

Unlike a callback-based continuous error norm, callers directly supply
finite field differences and edge enrichments, retaining defects small
relative to an unrelated field offset. This is an additional model/API,
not a change to the existing continuous error-norm function. Floating
arithmetic uses long double accumulators, and reportable norms are binary64;
the native qualification is on a Linux binary80-long-double host. This
is not interval arithmetic. Mesh admissibility and physical gradient
conditioning are governed by existing mesh validation.

Reproduction (standalone native scope):
    bash verification/experiments/quadratic_defect_3d/run.sh /tmp/g8t07-O2 O2
    bash verification/experiments/quadratic_defect_3d/run.sh /tmp/g8t07-O1 O1

The Python oracle builds the polynomial in monomial barycentric basis,
differentiates it using the exact rational inverse of independently
specified triangular coordinate transforms, and integrates products
using factorial moments. The cube study uses P2 interpolation of x^2
minus its P1 interpolation (h=1/n), with exact L2=h^2/sqrt(30)
and H1 seminorm=h/sqrt(3). A separate native test cross-checks the
existing 125-point callback-based Duffy integrator on a mixed quadratic
field. No physical measurements or unrestricted error-bound claims.

Native O2 results: 6/6 scoped tests, 128 skew tetrahedra and five
structured cubes, 399 independent exact rational/analytic comparisons,
maximum relative norm discrepancy 1.089734e-16. The five cube meshes
span 6 to 24,576 tetrahedra. Halving h gives a factor of four in L2
and two in the gradient seminorm. Reference datasets are in `data/`.
Three source mutation controls are supplied separately in `mutations.sh`.
