# Experimental continuous scalar closed-cavity dielectric layout

The public header `toxal/physics/scalar_cavity_layout_2d.hpp` adds a local
continuous dielectric layout optimization to the previously verified
`scalar_optical_cavity_2d` eigen solver. The model is a closed scalar Ez
Dirichlet mathematical cavity with positive nondispersive epsilon,
constant permeability, and fixed geometry; it is not a vector Maxwell
topology optimizer, an open resonator, radiation/loss/Q prediction or
fabrication validation.

Each triangle has density rho in [0,1] and
epsilon_r = (1-rho) low + rho high. Density may be shared by user-specified
cell groups, or independently assigned to every triangle. The exact
physical-area weighted mean density equals a declared fill fraction.
Optimization selects an ascending computed Ritz mode, minimizing its
scaled eigenvalue or matching a positive target via half-square relative
eigenvalue error. The native sparse eigensolver returns converged Ritz
residuals but does not certify global spectral ordering outside its
computed subspace.

For a separated normalized generalized eigenmode K u = lambda M u,
with material entering only the consistent mass, its local derivative is

```text
d lambda / d rho_g =
    -lambda (epsilon_high-epsilon_low) sum_{e in g} u_e^T M_e^unit u_e / (u^T M u)
u_e^T M_e^unit u_e = A_scaled/12 ((sum_i u_i)^2 + sum_i u_i^2)
```

The code uses the same normalized geometry scale as the native cavity
assembly. The selected mode must be converged and separated from both
neighboring computed modes (above and below where applicable). The
requested eigen budget must permit mode_index+2 modes; only those required
are solved. Gap threshold is at least ten times the native eigen tolerance.
A gap violation rejects an initial/evaluation point explicitly and makes a
trial ineligible, not a differentiable result. No clustered-mode derivative
or generalized eigenvalue crossing tracking is claimed.

The optimizer projects in the physical-area metric onto box and fill
constraints, then performs bounded Armijo line search; every accepted
objective decreases strictly. It records tested densities, gap rejection,
projected local residual, actual eigen evaluations and operator/linear
iteration counts. A projected-stationary result is not a globally optimal
layout. Different initial densities may lead to different stationary
points; use independent coarse sweeps, multistart and finer mesh studies
to characterize sensitivity. Continuous densities are mathematical
interpolations, not manufacturable binary layouts.
