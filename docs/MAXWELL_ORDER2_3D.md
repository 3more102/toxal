# Experimental degree-2 H(curl) tetrahedral cavity FEM

This is an extension of the native degree-1 Nédélec first-family element.
The implemented first-family degree-2 space on affine tetrahedra
has dimension 20: two basis coefficients per edge and two per triangular
face. The basis is hierarchical in geometric entities, **not** a set of
unit dual edge/face moments.

For ascending global corner indices (a,b,c), with barycentric coordinates
lambda and Whitney edge form W_ab=lambda_a grad(lambda_b)-lambda_b grad(lambda_a):

* edge (a,b): lambda_a W_ab, lambda_b W_ab
* face (a,b,c): lambda_a W_bc, lambda_b W_ca

The third face form is their negative sum. This convention ensures that
shared edge and face tangential traces agree even under arbitrary local
node permutations. Reference coordinates are in the original element's
local ordering; global coefficient keys are canonical. Multiplying the
Whitney form by lambda and applying the product rule gives a linear curl.
The element mass and curl matrices integrate exact barycentric monomials
of degree four and two, respectively.

The cavity assembler uses the same native streaming CSR builder as the
degree-1 solver, imposing PEC on every exterior edge and face amplitude.
It supports positive real scalar relative permittivity and permeability,
constant per tetrahedron. The bounded existing dense generalized eigensolver
can solve up to 512 free amplitudes; the sparse degree-1 cavity solver is
unchanged and does **not** accept these degree-2 coefficients. Numerical
nullspace filtering is explicit, not a general topology proof.

Independent five-point-per-axis Duffy quadrature, Cartesian derivative
evaluation, independent boundary multiplicity, SciPy assembly and generalized
eigensolves verify element/global matrices, all linear vector fields, all
quadratic scalar gradient fields and PEC cube eigenvalues. A 3x3x3 cube has
774 free amplitudes and is therefore assembled natively but eigensolved
only by the independent reference. The 2x2x2 cube (196 amplitudes) reproduces
the first analytical frequency within about 0.31%; the degree-1 result on
the same mesh is about 7% low. On the exceptionally coarse 1x1x1 cube the
degree-1 first eigenvalue is accidentally closer; no monotonic p-improvement
is claimed for all meshes.

Run the scoped native CMake test `toxal_maxwell_order2_3d_reference`, or
use `verification/experiments/maxwell_order2_3d/run.sh SOURCE OUTPUT O2`
and then `python oracle.py OUTPUT/run1 REFERENCE_OUTPUT`.

This is lossless passive scalar material, fully closed mathematical PEC
cavity verification only. No ports, radiation, PML, absorbing boundaries,
curved elements, anisotropy, dispersive or lossy materials, driven
frequency-domain solution, higher-than-degree-2 element, sparse degree-2
eigen solver, physical measurement, hardware or general certification
is provided.
