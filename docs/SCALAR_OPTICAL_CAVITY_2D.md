# Closed scalar optical dielectric cavity (2D)

The native solver addresses the mathematical 2D scalar Ez eigenproblem
 -Laplacian u = (omega/c)^2 epsilon_r u
on a declared conforming triangle mesh, with u=0 on every exterior edge.
Relative permeability is one; cellwise real positive relative permittivity
is fixed and nondispersive. No vector 3D Maxwell eigenmode, transverse
waveguide propagation, losses, open radiation condition, Q factor, mode
volume, material dispersion or physical device statement is inferred.

Triangle input uses native mesh validation (valid indices, nondegenerate,
duplicate and inconsistent adjacent-side rejection). The exterior edges are
the one-incidence edges; vertices with exterior incidence must have degree
two (closed manifold loops). Each connected component must be anchored
by a Dirichlet boundary. The input is assumed a conforming nonoverlapping
2D embedding; this is not a general self-intersection or geometry repair tool.
Disconnected valid cavities and interior holes are allowed.

Use L = max coordinate bounding-box extent, assemble continuous P1 Dirichlet
stiffness K and consistent permittivity-weighted mass M in scaled x/L and
y/L coordinates. There is no dimensional m² mass conditioning in the sparse
pencil. All exterior DOFs are eliminated exactly. Returned field is restored
in original node order with exact zero on constrained nodes, normalized by
u^T M_scaled u=1. If alternate physical area normalization is wanted, divide
by L. Finite positive original eigenvalues lambda_scaled give vacuum
wavenumber sqrt(lambda_scaled)/L and f=c*k0/(2*pi), with c=299792458 m/s.

On the conforming fully Dirichlet domain, K is SPD. The existing native
generalized sparse Krylov solver computes the largest algebraic inverse-pencil
Ritz pairs Mx=mu*Kx. These correspond to the smallest original eigenvalues
1/mu. Recalculate Rayleigh quotients and original relative residual
||Kx-lambda Mx||/(||Kx||+|lambda|||Mx||) independently after normalizing to
M, and report maximum mass orthogonality defect. The result only reports
convergence if requested Ritz count and solver/original residual checks
succeed. Subspace capacity or solver convergence can limit output; there
is no claim of exhaustive global ordering from a bounded Krylov projection.
The adjacent computed relative eigenvalue gap is not a mode identity,
frequency uncertainty, or completeness witness; repeated eigenspaces
can rotate and should be compared as subspaces.

Independent evidence uses SciPy sparse shift-invert on separately assembled
shape-function matrices, eigenvalue/residual comparisons, weighted
subspace singular values for separated and repeated clusters, and analytical
uniform rectangle eigenvalues. Scale covariance and heterogeneous cases
are tested. No longitudinal mode, resonant device efficiency or physical
hardware/fabrication claims are made. Runtime and memory depend on mesh,
bounded eigensolver projection and CG iterations; no universal speedup.

The heterogeneous rectangular insert comparison uses mesh-aligned material
interfaces at each refinement level. The plot helper shows native scalar
field shapes and continuum convergence, labeled as ideal closed mathematical
fixtures; eigenspace signs/orientations are not physical observables.
