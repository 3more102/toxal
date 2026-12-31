# Experimental conservative RT0 thermal flux reconstruction

The native reconstruction takes a declared tetrahedral P1 temperature field,
positive scalar conductivity and constant source per cell, selected exterior
Dirichlet faces, and zero outward heat flux elsewhere. The Dirichlet datum
for this reconstruction is exactly the input P1 trace on those faces.
All connected cell components must have a Dirichlet face. No Robin,
nonzero Neumann, interior essential constraint, tensor conductivity,
temperature-dependent material, point source or contact is supported.

A single face-oriented integrated heat flux F (W) is shared by neighboring
cells. Raw physical flux is q_h=-k grad(T_h); interior starting flux is
the arithmetic average of the two oriented raw traces. Insulated boundaries
are fixed at zero. Free face corrections minimize a diagonal
conductance-weighted correction norm, using positive harmonic conductivity
times face area / projected centroid separation. This produces an anchored
sparse cell graph B W B^T, solved by native CG for the cell source mismatch.
It is NOT a full RT0 mass-matrix global minimization. A deterministic
spanning forest rooted at Dirichlet faces repairs remaining conservation
residuals from leaves to roots. After the actual returned face fluxes are
rounded, the code independently checks each cell's balance. Graph convergence
and balance_pass are separate: a tree-repaired result may satisfy balance
despite an unconverged graph solve, but this must not be mislabeled as
the graph minimizer.

On each tetrahedron the reconstructed field is

    q_R(x) = sum_i F_i_out * (x - v_i)/(3 V)

where v_i is the vertex opposite face i, V is the cell volume. The flux
normal component is constant and shares the same value across each
interior face. The representation reports centroid flux and scalar slope.
The local constitutive mismatch is exactly integrated as

    gap_K^2 = V/k [ |q_R(c)-q_h|^2 + slope^2 sum_i |v_i-c|^2/20 ] .

Under exact mathematical admissibility, matched Dirichlet trace, exact
flux equilibrium and insulated boundary imply the hypercircle identity:
gap squared equals the true temperature energy error squared plus the
reconstructed-flux error squared in inverse-conductivity norm. This is
a conditional mathematical interpretation, NOT a rigorous floating-point
certificate. The reported balance tolerance and numerical quadrature
comparison are not outward-rounded bounds; they do not establish exact
admissibility, validate a physical material or certify continuum accuracy
for arbitrary imposed data.

The benchmark independently derives exact piecewise-linear heat flux and
piecewise-quadratic temperature in a heterogeneous layered slab, checks
the native FE solution against a separate SciPy assembly, solves the
face graph independently, and verifies the returned RT0 normal traces and
quadratic mismatch via degree-two tetrahedral quadrature.
