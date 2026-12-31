# Native transparent dielectric stack inverse design

The separate optical_inverse_design API optimizes thicknesses of an
explicit, fixed sequence of positive-real nondispersive isotropic
nonmagnetic dielectric layers at normal incidence, with real positive
exterior indices. It minimizes the weighted mean reflected power on
explicit supplied wavelengths. It does not optimize material choice,
dispersion, roughness, angle/polarization, actual manufacturing, global
optimum, or a device radiation pattern.

## Stable analytic sensitivity

With x_j=d_j/L for supplied positive length scale L, k=2π/λ,
the usual exit-to-entrance reflection recurrence is

    r_j = p_j² (a_j + r_{j+1})/(1 + a_j r_{j+1}),
    p_j = exp(i k n_j d_j),
    a_j = (n_j - n_{j+1})/(n_j + n_{j+1}).

The exit reflection beyond the last interface is zero and the entrance
adds the final real interface without propagation. Differentiating each
cascade link gives

    local_j = 2 i k n_j L r_j,
    chain_j = p_j² (1-a_j²)/(1+a_j r_{j+1})².

After one backwards pass stores local and chain factors, one entrance-to-
exit pass forms dr/dx_j by multiplying the entrance derivative and all
preceding chain factors by local_j. Finally d|r|²/dx_j =
2 Re(conj(r) dr/dx_j). This uses O(Nlayers) work/storage per wavelength,
rather than two separate complete optical solves per layer as a central
finite difference does. The recurrence never uses growing phase factors.
Zero-width layers remain in differentiable algebra, because their derivative
can be nonzero; their reflection value agrees with the original solver's
zero-width omission within numerical precision. Extreme contrast interfaces
whose reflectance amplitude rounds to ±1, unrepresentable phases,
nonfinite derivatives, and unresolved denominators reject explicitly.
Existing optics forward routines are not modified.

## Bound-constrained objective and optimization

The band uses specified wavelengths and nonnegative weights (empty means
equal weight, at least one positive). Weights are normalized and each
wavelength gradient accumulated. Each thickness has an independent finite
minimum and maximum; fixed variables are allowed. Physical thickness bounds
are checked before scaling by L, and infeasible initial points are rejected.

At feasible x define p=clip(x-alpha*g,lower,upper)-x. A projected
Armijo step requires g·p<0 and J(x+p)<=J(x)+c*g·p, and strict objective
decrease. Backtrack alpha by one-half; grow accepted step by 1.5 up to
a supplied bound. Convergence is assessed using the infinity norm of
x−clip(x−g,lower,upper), so a nonzero raw gradient at an active bound
may be correctly stationary. If iteration or line-search caps are
reached, status is explicit; accepted iterates and their objective,
projected-gradient norm, step, directional derivative and evaluation
count are returned. No global optimality guarantee, and a finite
training grid is not continuous-band certification.

Numerical validation includes finite-difference derivatives versus the
original solver, high-precision independent characteristic matrices,
exact single-layer quarter-wave and active-bound controls, broadband
held-out wavelengths and a direct measured work comparison. All numerical
materials and geometries are illustrative transparent-film fixtures.
