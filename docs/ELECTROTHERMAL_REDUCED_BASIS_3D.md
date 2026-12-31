# Experimental paired electrothermal reduced-basis model

This is distinct from the existing thermal-only affine reduced basis.
The new stationary one-way DC→heat model trains **two** Galerkin bases
from native finite-element solutions on one fixed conforming tetra mesh.
Electrical conductivity, thermal conductivity and background cell heat
are independent declared nonnegative affine modes with an explicit
parameter box. Thermal boundary condition is zero rise on specified
vertices with insulated remaining boundary; electrical nodes have
specified normalized lifting values in [0,1], scaled by drive voltage.
Every full training solve requires physically anchored components.

Training uses unit-drive DC snapshots (the linear normalized correction
is independent of voltage magnitude) and actual DC-Joule plus background
heat snapshots at the training voltages. Two-pass Euclidean
orthonormalization retains a bounded number of independent snapshots.
Online prediction solves two small SPD Galerkin systems, not a native
full-order iterative solver. The electrical field is reconstructed as
`V=drive*lift + Qe*z`, including nonzero Dirichlet lifting. For each
electrical material mode, the offline projected Joule tensor stores
the full bilinear terms of the electrical gradient basis **including
the lifting** against thermal test basis functions:
`J[k,l,a,b]=sum_cells sigma_mode[k]*volume*dot(grad(psi_a),grad(psi_b))*mean(Qt_l)`.
The thermal RHS contracts the tensor with electrical coefficients twice,
adds the reduced background heat, and solves the thermal reduced system.

The predictor then independently recomputes actual physical gradients
from the rounded reconstructed voltage, direct cell-average Joule
dissipation and full P1 heat load. It reassembles the full electrical
and thermal weak residuals using retained affine matrices and checks
the projected Joule RHS against the direct rounded-field projection.
An in-box prediction is **Accepted** only if both residual norms and
the relative projection defect meet the supplied tolerances. It reports
weak terminal electrical work/current and thermal generation/removal as
diagnostics, not a continuum/state error certificate. Out-of-box returns
no fields; ResidualTooLarge returns diagnostic trial fields only. There
is no automatic full-order fallback; use the conventional native
`make_affine_electrothermal_problem_3d` plus full solver when needed.

The model deliberately retains full sparse affine matrices and cell
geometry to audit the actual reconstructed fields. The
`stored_double_count()` is a numeric payload count (not allocator,
index or total RSS accounting); no general storage reduction or online
complexity independent of mesh is claimed. Online expensive full-order
factorization/iteration is avoided, but full residual auditing still
scales with the mesh. Snapshot rank/order and declared parameter
coverage influence acceptance; held-out tests below do not prove
general accuracy. Scope excludes temperature-dependent feedback,
nonlinear/dispersive materials, optical or arbitrary source fields,
nonzero thermal lifting, remeshing, physical hardware or certification.

Use the dedicated scoped CTest `toxal_electrothermal_reduced_basis_3d_reference`.
The verification package contains separate training/held-out sequences,
low/high-rank comparisons, actual native full-order comparisons, an
independent SciPy full FE reference, and independent reprojected
Galerkin solution using exported full-order snapshots and direct Joule
source rather than the native offline quadratic tensor.
