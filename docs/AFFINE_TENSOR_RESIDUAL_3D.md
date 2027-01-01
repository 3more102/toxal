# Exact polynomial strong/face residual indicator for affine tensor material

The existing generic residual estimator documents its cell-source term
as h_K ||f|| and uses one reconstructed cell-averaged conductive flux
per tetrahedron. This is appropriate to the scope it declares, but does
not integrate the full strong residual associated with **affine
within-cell conductivity**: the conductive flux then changes within a
P1 tetrahedron and its divergence need not vanish. The new, separate
diagnostic takes the actual represented P1 nodal field u and, for each
cell, the four symmetric positive-definite tensor K_i and source f_i
values in its local vertex order. Interpolation is affine; convexity of
the SPD cone makes K(x) positive definite throughout each cell.

For q=-K(x) grad u_h and the equation div(q)=f, the actual strong
residual is r_K=f-div(q). The constant gradient and affine tensor make
q affine and div(q) constant per cell. The source residual is affine.
Its cell norm is evaluated exactly as a polynomial:

    ||r||_K² = V/20 * (sum_i r_i² + (sum_i r_i)²).

For an interior face, the outward normal of its first owner defines
r_F=(q_first-q_second)·n. As q is affine on each adjacent cell, this
jump is also affine on the triangular face. On selected exterior
faces the mismatch is q·n minus the supplied affine Neumann outward
flux or the constant-h Robin flux h(u-ambient), where ambient is P1.
All three face mismatch values are integrated using exact triangular
P1 mass:

    ||r_F||_F² = A/12 * (sum_i r_Fi² + (sum_i r_Fi)²).

Only explicitly selected exterior faces are evaluated. Unselected
exterior faces are **not** presumed insulated. Input face ordering
may differ from canonical ordering; associated parameter values are
reordered with node identifiers, and duplicate or interior boundary
assignments are rejected.

The unweighted local indicators are h_K ||r_K||_K and
sqrt(h_F) ||r_F||_F, using longest edge diameters. The squared
interior face contribution is split equally between its two owners;
natural boundary contributions are assigned to their exterior cell.
The reported local/global totals combine the appropriate nonnegative
terms by Euclidean norm. This is **a finite polynomial residual
indicator**, not a guaranteed continuum error bound, energy-scaled
indicator, local flux equilibration, or claim of convergence of an
arbitrary input field.

The implementation obtains the flux divergence from centered
differences of the tensor values before multiplying by grad u, so a
constant coefficient gives exactly zero divergence independently of a
large common flux offset. It retains affine per-vertex flux values, uses
long-double geometry/work arithmetic and scaled Euclidean mass
integration, and validates the existing SPD contract at each vertex,
geometry, finite input, external faces and output range. It does not
provide an interval certificate; results on unusually ill-conditioned
geometries or material values can lose relative accuracy or be rejected.
Platforms with a narrower long-double exponent range may reject extreme
intermediate values. Norms beyond binary64 are rejected, while values
below binary64 rounding resolution can round to zero.

## Verification and actual baseline distinction

```sh
bash verification/affine_tensor_residual_3d/run.sh /tmp/toxal-affine-residual-o2 O2
bash verification/affine_tensor_residual_3d/run.sh /tmp/toxal-affine-residual-o1 O1
python3 verification/affine_tensor_residual_3d/mutations.py /tmp/toxal-affine-residual-o2 /tmp/toxal-affine-residual-mutants
```

Use new output directories. The native tests cover exact affine
volume and mixed Neumann/Robin face norms, a manufactured anisotropic
material, discontinuous affine interior face jumps and equal split,
all 24 tetrahedron vertex permutations and reordered face values,
extreme constant flux with tiny residual, large constant field offset
and invalid input controls. The independent reference interprets all
submitted binary64 inputs as rational numbers, solves the gradient
and each Cartesian flux-component gradient via exact Cramer's rule,
integrates the full consistent volume/face mass matrices, and computes
face normal lengths, diameters and norm square roots with 110 decimal
digits. It independently constructs face ownership, ordering and
interior conservation bookkeeping. Results include actual native CSV,
input cases, high-precision reference and comparisons.

The actual inherited source-only diagnostic is also run on a single
unit tetrahedron with k=1+x, u=x, f=-1 and supplied average flux
(-1.25,0,0). Here div(q)=-1 exactly and the strong residual vanishes.
Its source-only indicator was 0.57735026918962606, while the new
strong residual indicator was exactly zero. These are different,
explicitly scoped diagnostics, not a claim that the historical API
was intended to compute the full residual of affine K.

A manufactured anisotropic box uses K_xx=2+x, K_xy=0.25y,
K_yy=3, K_zz=4, u=x, f=-1.25, q=(-2-x,-0.25y,0).
The driver builds actual conforming tetrahedra with alternating cell
orientations, supplies exact mixed natural data and checks the
strong residual, jumps, natural mismatch and divergence over mesh
refinement. It records scientific CSV data independently of
host-dependent elapsed time. No PDE solution or physical experiment
is claimed by this manufactured-field evaluation.

The existing residual estimator and PDE solver are unchanged.

## Recorded native results

GNU C++ 14.2/Linux binary80 intermediate arithmetic. All six focused
native tests passed. The independent reference validated 83 admitted
cases with 1,541 norm/flux-divergence comparisons and five invalid or
overflow controls. Maximum observed relative discrepancy was
1.509358e-16. Three deliberately modified native variants were rejected
by the independent oracle on the first mixed case: removing cell flux
divergence, counting the shared face squared indicator twice, and
using one cell-average flux instead of local face vertex values.
These are injected faults, not faults in the accepted implementation.

Actual manufactured box computations on 6, 48, 384 and 3,072 cells
(18, 120, 864 and 6,528 faces) produced exactly zero global
indicator, strong residual, interior jump, selected natural mismatch
and divergence defect in the recorded binary64 outputs. The associated
host times were approximately 0.063, 0.189, 19.306 and 92.640 ms;
these are shared-host observations, not a portable performance claim.
The old baseline/source-only and new strong residual values also
matched the recorded comparison above.

The two new source/test translation units are registered once in
the actual core and aggregate unit test CMake targets and compile
warning-free. Existing geometry, conductivity and residual-estimator
source/header blobs were unchanged across all 20 inspected isolated G6
feature branches. Full integrated regression remains separate from
this scoped numerical gate.
