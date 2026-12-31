# Lowest-order PEC cavity discrete mode audit

The native audit accepts an exact lowest-order Nedelec cavity pencil assembled
on a declared tetrahedral mesh and full canonical edge mode vectors. It
does not trust the eigensolver's stored residual or convergence flag. It
reconstructs the PEC topology, scalar potential gradient incidence G (including
relative potentials of disconnected PEC boundary surfaces) and the sparse
gradient Gram H = G^T M G. The constrained edge field is normalized by
its maximum magnitude, so ordinary nonzero amplitude rescaling is immaterial.

The audit reports:

- exact zero tangential-edge coefficients on the PEC boundary;
- action-relative eigen residual ||Kx-lambda Mx||/(||Kx||+lambda||Mx||);
- relative curl-gradient operator defect ||KG||_F/(||K||_F ||G||_F);
- mass norm fraction of the gradient projection: ||G H^-1 G^T Mx||_M/||x||_M;
- recomputed projection residual and convergence, with a normalized RHS;
- independent Rayleigh quotient and relative eigenvalue mismatch.

The curl-gradient test accumulates only touched scalar columns within each
CSR stiffness row, without constructing a dense KG or a dense gradient
projector. Each mode uses one native sparse Jacobi-CG projection if its
gradient RHS is nonzero. A numerical projection failure cannot pass. The
overall audit requires all modes to pass plus the operator defect gate.
The audit does not recompute or qualify a separately stored frequency field;
the eigenvalue and edge vector are the audited quantities.

These are floating-point diagnostics for the provided lowest-order discrete
pencil. They are not rigorous residual enclosures, pointwise div(epsilon E)
bounds, a proof of no spurious modes for arbitrary topology, continuum
accuracy certification, a full-spectrum ordering/coverage proof,
higher-order Nedelec support, radiation or physical-device validation.
Closed passive mathematical cavity examples use independent SciPy
finite-element assembly and analytical rectangular cavity convergence.
