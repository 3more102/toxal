# Classical physics-constrained reduced-basis thermal coupon

This is a reduced-basis Galerkin surrogate, **not** a neural network or
trained regression. The declared model is a stationary scalar
three-dimensional P1 finite-element conduction problem written for
temperature rise relative to a constant positive reference temperature.
Vertices prescribed at zero rise are thermal anchors; the remaining
exterior faces are insulated. Each connected component must be
anchored. Nonnegative cellwise conductivity and volumetric source
components are combined with finite nonnegative parameter weights.
The declared training/online parameter box must enforce strictly
positive conductivity in every tetrahedron. Unsupported negative
material/source weights and malformed arrays are rejected.

Use `train_thermal_reduced_basis_3d(coupon, training, options)` with
synthetic or otherwise explicitly supplied parameter points. Each
training snapshot is an actual conventional native full P1 FEM solve
of the same affine cell coefficient/source problem. Two-pass Euclidean
Gram-Schmidt with a relative dependent-snapshot threshold and explicit
rank cap forms a basis V. Offline assembly uses native tetrahedral
physical gradients and exact constant-cell integration to assemble
each affine component A_j and source f_j. Reduced stiffness/load
components are V^T A_j V and V^T f_j. Online prediction combines these
small matrices and solves the SPD Galerkin system by Cholesky. The
predicted field is a temperature rise; add the reference temperature
to interpret absolute temperature.

The model retains full affine sparse matrices for a direct weak
residual audit on the **actual returned rounded nodal field**; it
does not evaluate an optimistic cancellation-prone squared residual
Gram expression. The audit computes the unconstrained Euclidean
residual norm in W, and accepts only if it is no greater than
max(absolute_tolerance, relative_tolerance * free_rhs_norm).
Out-of-domain parameters produce no field; a residual rejection
returns a clearly labeled diagnostic trial field. The latter must not
be presented as a qualified prediction. The result also exposes the
signed assembled global heat balance, constrained-node weak reaction,
and Galerkin energy defect u^T(Au-b). These are mathematical equilibrium
and projection diagnostics, **not** a continuum/state-error bound,
local physical flux certificate or fabrication/safety validation.
For a rejected in-box query invoke the existing conventional full FEM
through `make_affine_thermal_rise_problem_3d`. A different physical
parameter box requires intentional validation; it is not extrapolated.

Bounds: up to eight components each for conductivity and source,
200000 vertices/tetrahedra, 128 training points, rank at most32 and a
conservative pre-allocation numeric storage cap. Training data must
be inside the declared box. The model's stored-double count includes
basis, source vectors, reduced matrices and sparse numeric entries;
CSR indices, metadata and temporary work are excluded from that count.
Reported process RSS is a separate measured quantity.

The experiment `verification/experiments/verify_thermal_reduced_basis_3d.cpp`
links against the native core and writes mesh, affine component values,
disjoint training/heldout parameters, native full-order and reduced
fields, energy/residual diagnostics and separate offline/online timing.
Its Python companion independently assembles conventional sparse P1
systems with NumPy/SciPy, recreates the training basis using independent
sparse snapshots, solves held-out reference and reduced systems, and
audits residuals/energy on the returned field. A uniform slab has an
analytical quadratic temperature-rise field; volume-integrated mesh
error is distinguished from near-exact nodal values. The heldout study
includes an intentionally undertrained basis and out-of-box requests.
Reported timings include the online residual audit and are observed
on one software environment, not guaranteed speedups or physical
thermal measurements.
