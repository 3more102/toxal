# Passive scalar time-domain Lorentz dielectric, periodic 1D

A separate native 1D periodic solver extends the earlier nondispersive Yee
implementation with one passive Lorentz oscillator per electric node.
The previous APIs are unchanged. This is not a model-fitting tool,
anisotropic/vector/3D solver, multi-pole or Drude model, open-boundary/PML
material coupling, nonlinear dielectric, actual fabricated material model,
or general unconditional FDTD stability guarantee.

## Constitutive variables and update
For real epsilon_inf>0, strength Delta>=0, resonance omega0>0 for Delta>0,
and damping gamma>=0, normalized p=P/epsilon0, v=p_dot/omega0:
    p_dot = omega0*v
    v_dot = omega0*(Delta*E-p)-gamma*v
The field equation is eps_inf E_dot + p_dot = -c*partial_x(Z0 H).
E,p,v at integer step; H at preceding half-step. Uniform dx,dt in SI.
At each step the existing periodic Yee Faraday difference is followed by a
local time-centered constitutive solve. Define s=c*dt/dx,
F=-s*(H_new[i]-H_new[i-1]), d=omega0*dt/2, g=gamma*dt/2.
Eliminating the three simultaneous midpoint equations gives
    v_mid = (v+d*(Delta*(E+F/(2 eps_inf))-p)) /
            (1+g+d*d*(1+Delta/eps_inf))
    dp=2*d*v_mid
    p_new=p+dp; E_new=E+(F-dp)/eps_inf; v_new=2*v_mid-v.
This is not an explicit oscillator update requiring its own oscillator CFL.
The electromagnetic strict sub-CFL based on min(eps_inf) remains required.
Very large omega0*dt is stable in this ideal model under the energy relation,
but physically under-resolved in time; no accuracy claim without refinement.
Unsupported numerical ranges fail rather than publish nonfinite outputs.

Zero-strength nodes require p=v=0; heterogeneous node parameters supported.
All-zero-strength calls dispatch to the existing native nondispersive solver
to preserve its exact outputs. Complete staggered state may be passed to
restart. Initial spans are never modified. Zero steps returns original state.

## Discrete energy
Normalized energy (multiply by epsilon0 for J/m^2) is
    dx/2 sum_i [eps_inf E_i² + H_i^-(H_i^- - s*(E_{i+1}-E_i))
                + (p_i²+v_i²)/Delta_i]
with the last term omitted on zero-strength nodes. The field quadratic is
evaluated as a positive completed square under strict CFL; material term is
positive. The midpoint material equations give its energy change exactly as
E_mid*(p_new-p) - 2*g*v_mid²/Delta per node before dx multiplication. Ampere's
law cancels the polarization exchange, periodic staggered field-energy
terms telescope, so discrete energy is conserved for gamma=0, and the
damped loss ledger increments dx*2*g*v_mid²/Delta. In finite precision the
energy identity has roundoff; diagnostics report the actual initial/final
modified energies and accumulated nonnegative loss.

## Independent dispersion and refinement
With exp(-i Omega n) and Fourier k on the grid, midpoint temporal frequency
omega_hat=(2/dt)*tan(Omega/2); effective susceptibility for the fixed pole is
Delta*omega0²/(omega0²-omega_hat²-i gamma omega_hat).
The discrete Yee relation for the coupled lossless branches is
    sin²(Omega/2)*(eps_inf+chi)=s²*sin²(k*dx/2).
The verification suite independently initializes both lossless discrete
frequency branches from their characteristic relation, propagates actual
native fields, and compares with the exact Fourier time factor. Heterogeneous
tests independently solve the simultaneous 3x3 constitutive equations with
double and 60-digit arithmetic. Separate continuum Fourier matrix-exponential
reference with time/space refinement verifies accuracy, not merely stability.
All fixtures are ideal mathematical passive dielectrics, not measured optical
materials. The verification/lorentz_fdtd_1d scripts reproduce the datasets.

O(N) storage and O(N*steps) native CPU work; no GPU or hardware assertion.
