# Sparse entity-block equilibration of a positive H(curl) shift

For the existing second-order PEC cavity matrices assembled from positive
real isotropic cell materials, this solver prepares the strictly positive
mass shift A = K + alpha M, alpha > 0. It is a mathematical coercive
operator, not a real-frequency resonance or driven-wave model. The
existing two canonical amplitudes on each edge or face form separate
2x2 principal blocks. Scalar equilibration is the comparison baseline.

For an entity block B = L L^T, the block transform T = L^{-T} is computed
using normalized correlation and a stable two-factor Schur remainder.
The operator is assembled as T^T A T on the original sparse entity graph;
each 2x2 block is accumulated in extended precision and mirrored.
No dense global matrix is formed. Whole-operator symmetry and local
block positivity are required. This is not an independent proof of
global SPD for arbitrary user-constructed matrices; use the native
positive-material assembly.

Solve the transformed system with native conjugate gradients and
recover the original free-DOF field x = T y. The scaled tolerance is
chosen using a conservative block-factor norm bound. A returned
`converged` flag requires both native-CG convergence and independently
recomputed original-coordinate residual within the original requested
absolute/relative tolerance. A failed iteration budget gives an
unqualified approximate field, never a successful solution. The
prepared operator can be reused for multiple right-hand sides.

Example:
```cpp
auto prepared = toxal::physics::prepare_maxwell_order2_shifted_3d(
    cavity_matrices, 10.);
auto solved = toxal::physics::solve_maxwell_order2_shifted_3d(prepared, rhs);
if (!solved.converged) { /* reject approximation */ }
```

The supplied mathematical cavity benchmark compares scalar and entity
equilibration using analytic manufactured coefficient vectors and
independent SciPy sparse reference, including heterogeneous positive
materials. Independent block Cholesky/congruence reconstruction checks
the actual sparse transformed operators. Geometry scale covariance is
also tested. Number of iterations, setup time, solve time and matrix
storage are reported separately: fewer iterations do not guarantee lower
total runtime, particularly for a single small RHS. This solver makes
no assertion about eigenmode spuriousness, field divergence,
continuum accuracy, radiation, or physical devices.
