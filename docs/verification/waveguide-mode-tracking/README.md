# Common-mesh scalar waveguide modal tracking

Use `track_waveguide_modes_2d(previous_problem, previous_result,
current_problem, current_result, options)` after solving both native
P1 scalar waveguide eigenproblems. It does not invoke or modify the
eigensolver. The meshes (coordinates, node/triangle connectivity ordering),
polarizations and canonical Dirichlet node sets must match exactly. The
material layout or wavelength may change on this common mesh. A changed
mesh requires a separately specified transfer/metric that this API does
not claim. Only resolved, converged native results are tracked; unresolved
light-line candidates cause explicit abstention.

The fixed geometric P1 mass matrix G uses the exact linear triangle
consistent mass proportional to A/12 [[2,1,1],[1,2,1],[1,1,2]], normalized
by a common maximum area to remove irrelevant SI scale. This is a
geometric L2 comparison of scalar fields in the same polarization, not
a physical optical-power or full-vector electromagnetic overlap. Each mode
is amplitude-normalized before two-pass modified Gram-Schmidt in this
metric. Nonfinite, zero or numerically dependent group fields are rejected.

For each snapshot group the overlapping intervals [g-b-d/2,g+b+d/2]
transitively, where g is the native light-line squared-index gap, b is
its discrete residual distance bound, and d is the explicit gap tolerance.
Only groups of equal dimension are eligible for identification. Let Q
and R be their G-orthonormal bases of dimension m. The score
max(0,min(1,||Q^T G R||_F^2-(m-1))) is a conservative lower estimate of the
smallest squared principal cosine (in exact arithmetic all squared
principal cosines are <=1). For a singleton this is the usual squared
normalized overlap, invariant to field sign and scaling. For a degenerate
group it is invariant to an internal basis rotation. A match is reported
only if it is reciprocal, exceeds the requested minimum, and has a
strict margin over both sides' runner-up. A significant overlap with
a differently sized group conservatively blocks affected groups
(potential split/merge). Only group-level identity is asserted; there is
no arbitrary individual assignment inside a degenerate space. An omitted
or unmatched group is not identified with any earlier mode. Candidate
counts are bounded to 64 per snapshot; cost is finite geometry mass
applications/orthogonalization and all intergroup comparisons, not a
second waveguide solve.

Validation program `verification/experiments/verify_waveguide_tracking_2d.cpp`
compiles against the native core and writes raw data to an existing output
directory. Python companion independently constructs geometric and
material-weighted P1 mass/operator matrices, uses SciPy generalized
eigenvectors, QR and singular values for subspace comparisons, and
finite-window analytic slab roots for mesh convergence. It uses synthetic
lossless scalar slab guides (including independent disconnected guide
patches to test true modal-index crossing without claiming optical
coupling). These tests are numerical, not a measured or fabrication-ready
photonic device. No full-vector Maxwell, lossy, dispersive, or remeshed
continuation claim is made.
