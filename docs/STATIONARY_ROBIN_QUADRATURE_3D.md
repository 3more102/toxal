# Opt-in positive degree-four Robin quadrature for stationary 3D diffusion

The historical stationary 3D assembled and matrix-free P1 diffusion
solvers integrate Robin faces with a positive three-point degree-two
triangle rule. This is retained as the **default**, including callback
sample locations/counts. The degree-two rule need not integrate cubic
h N_i N_j and h a N_i exactly when the transfer h and ambient field a
are affine on a planar triangular face. G7's separate affine Robin
operator supplies independent exact polynomial moment references.

This lane adds the public, opt-in selection

```cpp
ScalarDiffusion3DProblem p;
// configure mesh, conductivity, boundary data...
p.robin_quadrature = RobinFaceQuadrature3D::DegreeFourPositive;
```

The selected six-point rule consists of the two three-point symmetric
barycentric orbits already familiar from positive degree-four triangle
quadrature. Its positive weights permit the existing rank-one
matrix-free Robin factors; the rule integrates the cubic affine
products exactly in real arithmetic (floating-point coefficients have
normal numerical rounding). It also integrates polynomial products
through degree four at the declared rule's scope, not arbitrary
spatial callbacks or discontinuities.

The selected rule is used consistently in the actual stationary
assembled solver (and its shared direct/adjoint assembly),
matrix-free solver, independent weak-form energy evaluator and
conservative face-heat reconciliation. The matrix-entry reservation
is derived from selected sample count. Invalid enum values are
rejected before assembly/auditing. For reconciliation, the opt-in
rule uses centered nodal temperature differences matching the energy
audit, while historical default arithmetic is unchanged. The volume,
Neumann and transient heat rules are **not** changed. Default enum is
DegreeTwo. An explicit DegreeTwo choice is verified identical to
default in the native manufactured unit case. Source-level callers
can retain defaults; rebuild compiled consumers because the public
problem struct gains a trailing option.

The new option does not silently reinterpret all Robin callbacks as
affine. It changes sample locations/counts only when requested;
stateful callbacks and nonsmooth material/ambient fields need separate
verification. A callback is still validated at the sampled points,
not certified throughout its face.

## Reproducible actual solver and independent reference

```sh
bash verification/stationary_robin_quadrature_3d/build.sh /tmp/toxal-robin-high-o2 O2
bash verification/stationary_robin_quadrature_3d/build.sh /tmp/toxal-robin-high-o1 O1
python3 verification/stationary_robin_quadrature_3d/mutations.py /tmp/toxal-robin-high-o2 /tmp/toxal-robin-high-mutants
```

Use new output directories. The scoped build compiles actual changed
and inherited FEM/Linalg solver files sequentially, links native
tests, and includes 42 existing diffusion/matrix-free/energy and
reconciliation tests. Verification uses Python 3, NumPy and SciPy;
the independent reference assembles the entire Cartesian P1 volume
matrix from exact rational Cramer's-rule gradients and cell volumes.
The exact Robin matrix/load is assembled from rational simplex
moments; the legacy matrix/load independently use rational
three-point shape values. Exact rational elimination is used for the
two smallest models, and independent SciPy sparse direct solves for
all sizes. It checks actual loads, both native low/high assembled and
matrix-free solutions, and exact-rational residuals using the actual
binary64 native solution values. It does not rely on merely testing
a quadrature utility.

Native tests establish through-degree-four barycentric moments and
positive points/weights; a single-tetra manufactured discrete load
that recovers the affine exact field only with the opt-in rule;
matching matrix-free/CSR with three versus six factors per positive
Robin face; unchanged default and Neumann callback counts; invalid
enum rejection; and matching conservative face-rate/energy audit on
a cubic h*ambient integrand. That last case is a boundary rate
diagnostic, not a PDE solution claim.

The cube driver chooses represented affine target u=1+x+2y-z,
constant unit conductivity, affine positive h=1+x+2y and affine
ambient a=2-x+y+z. It creates the external **manufactured discrete
nodal load** by summing the exact boundary contribution from the G7
T18 operator and the analytically integrated constant-conductivity
weak action from the divergence theorem. Both low and high operators
solve the very same load. This is a numerical manufactured-discrete
verification, not a claim of a physical thermal experiment, continuum
PDE error convergence, or a universal improvement of high-order
quadrature for other data.

The data files contain the actual mesh connectivity, nodes, selected
faces, loads, native solutions, exact-rational independent residuals
and sparse-reference solutions. The native rule/model correction is
compared without inventing hardware, timing or experimental data.

## Recorded actual native science

GNU C++ 14.2/Linux scoped native O2: all 5 new tests and all 42
existing tests passed. The independent rational/sparse comparison
covered 4 meshes (6/48/384/3072 tetrahedra, 12/48/192/768 boundary
faces, 889 nodes total); 8,001 comparisons, including exact rational
elimination for the two smallest systems, gave maximum native load
difference 4.441e-16, native-versus-independent solution difference
2.829e-13, exact matrix residual 2.264e-13, and small exact-vs-sparse
solution difference 1.332e-15.

Actual maximum nodal error of the legacy rule versus the affine target
was 8.6683e-3, 1.5541e-3, 2.4071e-4 and 3.4701e-5 across those meshes.
The selected positive degree-four rule recovered the affine target
within 2.803e-13 on all the same meshes, with assembled versus matrix-free
differences below 7e-15. The independent weak-form audit at the
exact manufactured field had maximum free residuals
0.0101852, 0.000636574, 0.0000397859 and 0.00000248662 with
degree two; all four selected high-rule values were below 7.80e-15.
Both solves converged and used 8/18/38/76 iterations in this case.
All positive Robin faces stored exactly three legacy vs six selected
matrix-free factors. The selected rule therefore increases that part
of the factor storage and per-face work; no universal speedup is claimed.

The exact T18 published parent is
3021cc33df11022c67dd56206a267809451baad6, tree
2ee1d167640d0209174ebc766a3b8960630950fc. This scoped feature does not
modify T18's local exact operator, the old default degree-two constants,
or historical scientific outputs. Source-level compatibility requires
rebuilding binary consumers because of the trailing struct field.
Full application integration and regression remain a separate release gate.

Three actual compiled consumer mutants were rejected: the stationary
solver ignoring the selected rule, energy audit ignoring it, and
conservative face reconciliation ignoring it. In particular the last
mutant incorrectly retained the legacy cubic Robin rate while the
independent energy audit used the selected rule. These are deliberate
desynchronization controls, not faults in the accepted implementation.
The final default and selected callback-count test also verifies that
Neumann retains three samples at either selection.
