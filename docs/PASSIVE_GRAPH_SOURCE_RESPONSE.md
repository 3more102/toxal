# Certified finite source response of a nonlinear passive graph

The existing exact-sign active-set solver encloses a unique equilibrium of a grounded passive threshold-sink graph. Direct outward subtraction of two independently certified endpoint boxes is sound, but can be unhelpful for small load changes at a large common operating point. This additive API encloses the finite source response of the same declared graph with much tighter bounds in suitable cases; it does not calculate a general local derivative.

For source vectors q0 and q1 and exact real endpoint equilibria x and y,

    F_i(x) = sum_j g_ij(x_i-x_j)+s_i*x_i+h_i*max(x_i-τ_i,0)=q0_i
    F_i(y) = q1_i.

The difference z=y-x satisfies A z = q1-q0, with A the passive graph Laplacian plus diagonal effective secant sink s_i+h_i α_i, α_i in [0,1]. For identical endpoint values the component difference is zero and any α in that range gives the same equation. The graph must be grounded by baseline sinks, as in the existing exact-sign solver.

Both endpoint fields are first rigorously enclosed using the existing exact-sign solver. If both root boxes lie below the threshold, α=0; both above, α=1. For proven opposite strict sides, put cold=min(x_i,y_i), hot=max(x_i,y_i). α=(hot−τ)/(hot−cold) is monotone nondecreasing in both cold and hot. Outward arithmetic encloses this fraction using the appropriate lower and upper box corners, safely falling back to [0,1] when a finite bound is not representable. Ambiguous thresholds retain [0,1]. Zero activation is counted as inactive because its contribution is zero. The baseline contribution bounds the lower diagonal even if rounding would produce a smaller number.

Let A_low and A_high have the componentwise lower/upper diagonals and unchanged graph edges. They are grounded inverse-positive matrices. For a nonnegative vector p, A_high^-1 p <= A^-1 p <= A_low^-1 p follows from the resolvent identity and inverse positivity. Signed δ=q1−q0 is split into its positive and negative parts; both are outward enclosed before applying that comparison. Four exact-sign certified nonnegative linear response solves suffice in the general case, with no solves needed for identically zero components of a load part. The final difference bounds are obtained by outward subtraction of the appropriate opposite positive/negative bounds and intersection with the independently valid direct bound. This accommodates mixed signed perturbations, crossings and nonrepresentable exact differences without silently rounding the input perturbation to a different problem.

Status CertifiedComparison means that both the direct and optional comparison enclosures have succeeded and been intersected. CertifiedDirectOnly retains the sound direct enclosure if optional work or numerical range prevents comparison, or when identical sources imply exact zero response after proving endpoint solvability. Other statuses withhold the field entirely. Existing endpoint and comparison solve options and an explicit comparison-solve cap bound effort. An optional comparison contradiction falls back to the direct bound, never publishing an empty intersection. Secant coefficients are returned only when the comparison succeeds, not asserted to be a single tangent Jacobian.

Outward scalar arithmetic encloses every binary64 operation by adjacent representable values (nextafter) except exact zero/identity/cancellation cases; checked IEC559 binary64 nearest rounding, gradual underflow, no excess precision, no fast-math, and correctly rounded operations are required. Replay disables contraction. Existing root signs are exact for supplied finite binary64 inputs. The certificate refers solely to exact real equilibria of the specified finite graph. It makes no claim about spatial discretization, uncertainty in physical parameters, continuum PDEs, hardware, medical use, or universal tightness/speedup.

Reproduce:

    bash verification/experiments/passive_graph_source_response/run.sh . /tmp/source-response-O2 O2
    bash verification/experiments/passive_graph_source_response/run.sh . /tmp/source-response-O1 O1

Independent reference enumerates every possible threshold active mask, solves each finite linear system using exact rational Gaussian elimination, retains only branch-consistent solutions, and checks unique exact endpoints, every returned finite response interval, and every nonzero-component effective secant bound. This is independent of the native solver and comparison algorithm. Directed cases include proven threshold crossing, signed source changes, a one-ULP change around a large common equilibrium, nonrepresentable exact source delta, identical inputs, grounded/unavailable inputs and a comparison budget fallback.
