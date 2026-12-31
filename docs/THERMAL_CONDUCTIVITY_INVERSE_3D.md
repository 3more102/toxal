# Experimental grouped 3D conductivity inference

`toxal/fem/thermal_conductivity_inverse_3d.hpp` fits a finite vector of
positive cell-group conductivities to declared weighted temperature
observations from one or more stationary P1 scalar diffusion states.

Each state supplies an identical tetrahedral mesh and cell ordering, its own
source and boundary conditions, and distinct nodal observations with
strictly positive weights. Its material fields must be empty because the
shared inverse model assigns isotropic cellwise conductivity. Every thermal
component needs a physical anchor. Conductivity bounds, prior, optional
initial guess and group labels are explicit. No measured data or physical
calibration is implied.

For observed nodal values y, predicted u, declared weights w, parameter k,
and normalized range r = upper-lower:

```text
J(k) = 0.5 sum_states sum_observations w (u(k)-y)^2
       + 0.5 lambda sum_groups ((k-prior)/r)^2
```

The native forward forms observation residual weights. The existing
stationary discrete adjoint computes the derivative of a fixed weighted
linear nodal objective with those weights, summed into shared parameter
groups. Because the existing sensitivity API owns its forward solve, one
gradient evaluation per experiment currently costs one direct solve plus
one native sensitivity call (primal + adjoint). The latter retains the
native matrix/factor reuse. Observation values from the two primal paths are
checked for consistency. Trial rejection uses direct solves only.

The inverse search normalizes each parameter to [0,1], projects bounded
gradient steps, accepts only strict Armijo decrease, and uses bounded
positive secant step estimates. It records every evaluated trial, accepted
steps, physical parameter values, objective terms, forward and sensitivity
counts, and local stationarity or line-search/iteration-limit stop.
A zero gradient at an active box is a projected condition, not an
identifiability certificate or guaranteed global minimum. Poorly constrained
data may leave multiple designs with nearly identical objective; a
regularization term selects near-prior solutions but introduces bias.
Holdout observations are never automatically included; callers must keep
the fit and independent validation experiments separate.

This is software-only stationary scalar conductivity inference, not a
general material inversion, patient model, physical device validation,
shape design or hardware guarantee.
