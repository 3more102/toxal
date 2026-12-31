# Fixed-geometry scalar closed-cavity sensitivity and projection

This extends the existing G3T06 scalar closed mathematical 2D cavity
assembly (positive real nondispersive permittivity, homogeneous
Dirichlet), not the waveguide assignment tool, vector Maxwell mode
tracking, or an inertia/eigenvalue-count proof. Evaluate at a declared
current material and signed cell derivative d(eps_r)/dp on the **same
mesh**. K and normalization length are fixed, M varies affinely.
Bounded complete dense reference spectrum: <=256 free DOFs,
<=8192 mesh vertices/16384 cells. Actual mass derivative is assembled
directly using signed P1 moments in the original coordinate scaling.
No open radiation, loss, hardware or physical material prediction.

For M-orthonormal eigenvectors u_i of K u_i=lambda_i M u_i, write
S_ji=u_j^T M' u_i. At a separated eigenvalue,
lambda_i'=-lambda_i S_ii. The M-normalization gauge gives
u_i'=sum_(j != i) [lambda_i S_ji/(lambda_j-lambda_i)] u_j
-0.5 S_ii u_i. Frequency derivative follows from f=c sqrt(lambda)/(2 pi L).

Numerical cluster adjacency uses relative gaps plus measured original
pencil residual margin, after independent mass orthogonality and
original residual audits of the full dense numerical spectrum. This is
a **numerical abstention rule**, not a rigorous eigenvalue enclosure,
certified spectral inertia/order, arbitrary perturbation interval or
global mode identity. Unresolved spectrum returns no derivatives.
A selected near-degenerate cluster returns no individual field,
eigenvalue or frequency derivative. The centroid is mean lambda and
its derivative is -mean(lambda_i S_ii) over the group.

For group U, coordinate projector P=U U^T M (not Euclidean symmetric).
Its derivative includes the changing mass term. In the current
M-orthonormal full eigenbasis, for i inside, j outside,
B_ji=lambda_i S_ji/(lambda_j-lambda_i) and
B_ij=B_ji+S_ij. Other entries are zero; P'=Q B Q^T M.
The internal gauge cancels entirely, avoiding small *internal*
denominators. The returned P/P' matrices use free-node row-major
coordinates. External gaps must be separated under the numerical rule.
For exactly repeated modes this projector derivative is basis-rotation
invariant; report centroid/projector only, not individual branch slopes.
Native checks P P'+P'P=P', separated differentiated eigen-equation and
normalization. Costs O(n^3) reference dense solve/audit, O(n^2) storage.

The independent verification uses SciPy dense eigenproblems assembled
from independent shape-function gradients and moments, independent
analytic derivative and actual recomputed central differences, a
rotated exact repeated pair, signed affine parameter sweep near
degeneracy, and the uniform-rectangle analytic sensitivity.
The mesh refinement reference is scalar only. No full Maxwell claim,
physical measurement or device design/validation.
