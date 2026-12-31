# Steady 1D bipolar semiconductor, conservative Scharfetter-Gummel model

Educational uniform-mesh nondegenerate Boltzmann drift-diffusion, fully
ionized fixed net doping, constant positive electron/hole mobility,
permittivity and temperature, zero generation/recombination. Ideal local
charge-neutral Ohmic contacts pin n and p to their equilibrium neutral
values. Electrostatic contact potential is neutral Boltzmann potential
plus separately supplied bias (SI V); a common voltage shift changes
potential reference but not physical fields/currents. No contact barriers,
recombination, degenerate statistics, quantum effects, field-dependent
mobility, temperature coupling, transient or multidimensional transport,
device calibration, physical hardware or production TCAD claims.

Let u=phi/V_T, N=n/n_i, P=p/n_i, d=(N_D-N_A)/n_i,
alpha=epsilon V_T/(q n_i dx²). The interior discrete Poisson residual is
alpha(2u_i-u_{i-1}-u_{i+1})+N_i-P_i-d_i. Let B(x)=x/expm1(x), with
small-x series. With delta=u_{i+1}-u_i the dimensionless SG electron/hole
face currents (positive conventional current toward +x) are
  j_n=B(delta)N_{i+1}-B(-delta)N_i;
  j_p=B(delta)P_i-B(-delta)P_{i+1}.
Multiply by q n_i V_T mobility/dx for A/m². For uniform neutral doping
and linear voltage, J= -q*(mu_n n+mu_p p)*(V_R-V_L)/L.

Since recombination/generation are zero each carrier current is constant.
Slotboom variables a=N exp(-u), b=P exp(u) give positive face conductances
G_n=B(delta)exp(u_{i+1}), G_p=B(delta)exp(-u_i).
Current follows the exact series resistance formula
j_n=(a_R-a_L)/sum(1/G_n), j_p=(b_L-b_R)/sum(1/G_p).
Positive interior a,b are contact-value interpolants weighted by cumulative
resistances from both directions; separate backward sums avoid losing a
small resistance tail through subtraction of almost equal totals. Contact
current differences use expm1. Equal contact bias gives identically zero
global current, with the shared Fermi reference shifted consistently.

The native equilibrium Boltzmann Poisson solution initializes the biased
problem. Freeze Slotboom profiles, solve Poisson with N=a exp(u),
P=b exp(-u) by damped Newton and positive tridiagonal Jacobian. Then update
Slotboom and line search the full coupled residual. Stop only when actual
target residual meets the specified tolerance and separate conservative
SG/charge-balance gates pass. |u| and normalized carrier logs are bounded
by 80, |bias/V_T| by 20, numerical range checked. These limits are numerical,
not a physical nondegeneracy criterion based on a band-structure model.
Invalid inputs throw; unconverged legitimate target gives explicit stop
reason, iterations/residual, and **empty fields**, not a certified
intermediate solution. No promise of convergence for arbitrary bias or mesh.

Reported currents are the globally conserved SG series-resistance currents.
Returned per-face currents are evaluated separately from converged carrier
values. Absolute deviations in A/m² and normalized defects using the
opposing local carrier-flux scale are both exposed: a tiny equilibrium
current is cancellation-dominated, so a relative-to-zero test would be
misleading. Charge balance uses trapezoidal volume charge and half-cell
correction to electrode charges, matching discrete Gauss law.

Verification compares an independent global SciPy nonlinear root of the
transport-eliminated coupled residual, with a separately assembled full
three-log-variable sparse Newton Jacobian verification on the smaller meshes
using analytic derivatives of the SG face laws. Neither uses the native
Gummel iteration or native fields as initial solutions. Uniform-doping analytical
Ohmic and equilibrium/low-field checks, mesh refinement and failed target
controls are separate. O(N) storage and linear work per transport or
tridiagonal Newton step; total cost depends on accepted iterations.
