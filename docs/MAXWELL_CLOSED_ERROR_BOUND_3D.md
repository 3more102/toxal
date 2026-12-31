# Passive closed Maxwell discrete a posteriori response bounds

The prepared passive PEC frequency response now supports
`audit_error_bound(point, edge_load, trial_edge_field, options)`, even
when the native GMRES iteration is stopped or failed to reach tolerance.
It rejects nonfinite inputs, nonpositive loss, incompatible geometry and
nonzero PEC trial DOFs. It does not certify spatial discretization or
continuum fields, and does not certify machine rounding. The declared
scope is an exact-arithmetic, lowest-order isotropic tetrahedral PEC
Galerkin system assembled with real positive mass and stiffness
semidefinite, uniform strictly positive loss tangent, no open boundaries.

Write A=K-(k²+i beta)M, beta=k² tau>0 and r=b-Ax. For exact discrete
solution u and error e=u-x, e^H M e defines the epsilon-weighted electric
field norm. Imaginary coercivity and Cauchy-Schwarz in M imply
`||e||_M <= ||r||_(M^-1)/beta`. With generalized eigenvalues lambda>=0
the combined curl-plus-mass norm is bounded by
`||e||_(K+k²M) <= ||r||_(M^-1) max_lambda sqrt(lambda+k²)/
sqrt((lambda-k²)^2+beta²)`. The maximizing lambda/k² is
sqrt(4+tau²)-1, computed without the small-loss subtraction cancellation.

For a reference tetrahedron, oriented lowest-order Nedelec mass has
six eigenvalues {1/60, 1/24 four times, 1/6}. Covariant Piola transport
and ||J||_2<=||J||_F give each local mass a scalar lower bound
epsilon*det(J)/(60*||J||_F²), unchanged by edge sign and permutation.
Assembling this to free-edge diagonal D gives M>=D; the implementation
uses half that analytic bound as numerical safety slack. Therefore a
direct mass-dual upper estimate is sqrt(r^H D^-1 r) and a coefficient
bound follows by dividing the electric L2 bound by sqrt(min D).
These are mathematical statements for the model's exact matrices;
ordinary floating operations and safety slack are not interval proof.

Optional finite-budget Jacobi CG on real and imaginary parts
approximates z=M^-1 r. No convergence assumption is necessary: the
identity
`r^H M^-1 r = 2 Re(r^H z) - z^H M z + (r-Mz)^H M^-1(r-Mz)`
gives a variational lower bound and an upper bound by replacing the
last term with its D^-1 upper bound. The reported tighter upper bound
is the minimum of this and the diagonal estimate. The native audit
assembles the weak residual from stored K/M and original trial field,
with entrywise fused real-pencil subtraction, an FMA low term of k²,
and compensated complex row sums to improve cancellation near resonance,
not the scaled iteration norm. It does not reproduce entry-by-entry
floating rounding of the solver's separately formed pencil, and is
not a machine-certified interval for that rounded operator.
Returned numbers must be interpreted as exact-arithmetic derived
bounds evaluated numerically. Stopping based on these requires
independently chosen acceptable tolerances; no auto-acceptance,
physics/fabrication/device guarantee, or continuum error assertion.

The dedicated native test covers manufactured discrete trials, finite
CG budgets, a real one-iteration GMRES hold, and invalid controls.
The study has 4 meshes (1,26,117,316 free edges; last two skew and
heterogeneous), 3 frequency ratios, 3 strictly positive loss tangents,
4 mass-audit budgets. Independent SciPy assembly/reference solves
check all 144 outputs; exact-bound effectivity near resonance and
conservative off-resonant behavior are distinguished. Raw data,
driver, oracle and plots reproduce this numerical study.

A separate one-free-edge scalar stress probe tests 18 near/off-resonant
cases down to loss tangent 1e-12 against 80-digit reference operations
on the represented inputs. The original split Kx/k²Mx residual suffered
relative error 1.45e-6 and a slight numerical under-enclosure; the revised
entrywise FMA and compensated implementation agrees within 1.1e-16 on
these 18 fixtures. This is measured numerical accuracy, not interval
certification, and more general ill-conditioned systems can still be
limited by assembly and arithmetic.
