# Static equilibrium semiconductor terminal differential response

The native `solve_semiconductor_terminal_response_1d(problem, options)`
requires both explicitly prescribed electrostatic Dirichlet contact
potentials and a converged original 1D equilibrium Poisson–Boltzmann
solution. No independent quasi-Fermi levels, transport, AC frequency,
oxide, terminal parasitics or measured device data are introduced.
A failed equilibrium, invalid input or nonrepresentable tangent is rejected.
The result pertains to this fixed-doping common-Fermi-reference equilibrium
model and all electrode charges/capacitances are **per unit area**.

For thermal potential u=phi/V_T, normalized mesh coefficient gamma and
fixed doping d, the original interior F_i =
gamma(2u_i-u_{i-1}-u_{i+1}) + sinh(u_i) - d_i = 0.
Differentiating in either independently perturbed explicit terminal
potential gives the same positive tridiagonal Jacobian, diagonal
2 gamma + cosh(u_i) and neighboring entries -gamma. For left/right
tangent t= d phi / d V_j = d u / d u_contact_j, prescribe boundary
values 1,0 or 0,1. The two interior RHS are gamma times the appropriate
endpoint-adjacent unit vector. Row equilibration and one factorization
solve both RHS without finite differencing the native equilibrium.
Return actual tangent residual on the returned field. Its charge
density derivative is -2 q n_i cosh(u) t / V_T.

The original first and last edge electric fields yield raw per-area
electrode charges sigma_L=edge epsilon E and sigma_R=-edge epsilon E.
These edge fields approximate the physical boundary derivatives only
to first order. Under the same smooth constant-permittivity model,
reconstruct boundary electrode charge by half-cell correction:

* sigma_L = epsilon E_first - dx rho_0/2
* sigma_R = -epsilon E_last - dx rho_N/2.

This follows integrating Gauss law from the edge midpoint to the contact.
It also preserves exact discrete conservation (up to equation residual
and rounding): sigma_L + sigma_R + dx*(rho_0/2 + sum interior rho_i
+ rho_N/2)=0. Differentiate this identity for each terminal tangent.
The native result reports both raw edge and reconstructed charges, both
capacitance matrices, charge/derivative balance defects and nodewise
potential/charge-density sensitivities. The reconstructed diagonal
capacitance adds the explicit half-cell derivative; off-diagonal terms
do not acquire endpoint terms because their endpoint tangent is zero.
For smooth solutions the boundary reconstruction improves order; coarse
unresolved boundary layers are not made reliable by this formula alone.

Capacitance matrix row denotes electrode and column denotes contact
perturbation. The model maintains a fixed common Fermi reference, hence
the terminal row/column sum need not vanish; the semiconductor's volume
charge varies too. It is not a two-terminal isolated capacitor model.
The analytic tangent uses the equilibrium already computed at the declared
tolerance, not a claim of exact nonlinear continuum solution.

The intrinsic zero-field finite-window continuum special case has
L_D=sqrt(epsilon V_T/(2 q n_i)), s=L/L_D, C0=epsilon/L_D,
C_LL=C_RR=C0*coth(s), C_LR=C_RL=-C0*csch(s).
The associated potential tangents are sinh((L-x)/L_D)/sinh(s) and
sinh(x/L_D)/sinh(s). This provides an independent mesh study of both
edge and half-cell formulas. For nonzero fields, verify by independent
central differences of terminal charge (same explicit equilibrium and
fixed doping) and separate sparse tangent assembly. Halving finite
difference step eventually exposes rounding/nonlinear tolerance effects;
the analytic tangent avoids that step-size error.

Compile `verification/experiments/verify_semiconductor_terminal_response_1d.cpp`
against the native core and run with an existing directory. Its CSV files
include the declared model inputs, nodal and face fields, analytic
Jacobian sensitivities, native perturbed-equilibrium central-difference
charges, terminal matrices and balance data. The Python companion uses
independent sparse nonlinear solves and two sparse Jacobian RHS, perturbed
equilibrium central differences, analytic intrinsic capacitance and
unscaled Jacobian extremal eigenvalues. All verification is synthetic
numerical scientific evidence, not physical capacitance certification.
