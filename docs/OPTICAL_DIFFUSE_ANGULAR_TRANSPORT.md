# Adaptive diffuse angular transport in the log domain

For a planar, azimuth-invariant scalar passive stack illuminated by
uniform incident radiance over a hemisphere, normal incident power
has density 2 sin(theta) cos(theta) d(theta). Thus x=sin²(theta)
gives a uniform integral over [0,1], with normalized tangential
wavevector s=n_incident sqrt(x). The solver integrates one TE or
TM polarization; unpolarized radiance is their equal-weight
average. This is an angularly incoherent ensemble, not a coherent
beam diffraction or angular field synthesis.

Each angular node uses the established oblique log-stack and positive
layer absorption integrals. Reflection, transmission and absorption
are summed with positive weights in logarithmic form; weak absorption
is not reconstructed from 1-R-T. Tiny integrated transmission can
therefore retain a finite logarithm even where linear power underflows.
An empty index-matched boundary has an exact unit transmission response.

Split the integration interval at exterior critical x=(n_exit/n_incident)^2
when inside (0,1). Map each physical interval [a,b] via
x=a+(b-a)sin²(pi*t/2), t in [0,1]; its Jacobian smooths square-root
behavior at both endpoints. Use interior positive Gauss-Legendre
8- and 16-point rules for each panel, with stable log-sums and log
absolute differences. Global component-wise error indicators are
sums of local differences relative to the corresponding positive
integral, preserving the ability to assess tiny transmission and
absorption. Choose the panel with the largest normalized error
contribution, bisect it, and repeat until all relative indicators
are within tolerance or the explicit evaluation/depth budget is hit.
The returned BudgetLimit response is the last evaluated integral,
not a convergence claim.

The 8/16 indicator is an observed discretization heuristic, not a
rigorous quadrature error bound. Very grazing nodes can round to the
incident tangential cutoff in binary64; those are replaced by its
nearest interior representable value and counted separately. Extremely
small reflection may underflow at an individual node (unlike the
existing logarithmic transmission and positive absorption fields).
The independent energy ledger is checked against the total incident
normal power. This finite planar numerical model is not a physical
radiometry validation or universal accuracy guarantee.

Independent reference uses high-precision unscaled E/H transfer
matrices and arbitrary-precision adaptive angular quadrature, rescaling
tiny components before integration. Requires mpmath.

```bash
verification/experiments/optical_diffuse_angular_transport/run.sh . /tmp/toxal-diffuse-angular
```

Observed 36 native integration requests and 18 independent 80-digit
angular references: 20 convergence estimates and 16 explicit
budget limits. The high-budget converged cases used 24--312 actual
angular nodes and no rounded grazing nodes. Maximum observed
reference error among converged results was 2.766e-12 in natural
log probability and 1.429e-15 in linear probability; native
log-energy ledger residual 1.448e-17. Four transmission integrals
underflowed in linear power with finite log(T), lowest converged
log(T)=-50273.2128276. Budget-limited cases had worst observed
absolute log-probability error 0.1430 and were not claimed converged.
These are finite-model numerical observations, not a universal
quadrature error bound or physical radiometric validation.
