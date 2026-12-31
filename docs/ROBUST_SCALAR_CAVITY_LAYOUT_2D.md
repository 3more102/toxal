# Finite-scenario robust continuous scalar cavity layout

This extension reuses the native closed scalar Dirichlet eigensolver and
its separated-mode consistent mass derivative. A fixed nominal continuous
group density x obeys 0<=x<=1 and area-weighted fraction f0. A scenario
declares positive low/high relative permittivities and a realized area f1.
The applied realization map is explicitly

- f1=f0: y=x;
- f1<f0: y=(f1/f0)x;
- f1>f0: y=((1-f1)/(1-f0))x + (f1-f0)/(1-f0).

These feasible affine maps preserve spatial ordering and deliver exactly
the declared area fraction; their density derivative is the coefficient c
of x (endpoint realizations are deterministic). This is an ideal
systematic density-bias model, not a manufacturing geometry/process
model, random field, probability distribution or physical tolerance.

Each finite scenario evaluates the same selected native separated Ritz
mode and declared nominal objective type/target, with its own material
and area. The smooth maximum is stable log-sum-exp:

    J_smooth = max(J_s) + tau log(sum_s exp((J_s-max(J_s))/tau))

where tau>0 is an objective-unit smoothing parameter (not temperature).
The exact finite scenario bound is max(J_s)<=J_smooth<=max(J_s)+tau log(S).
The gradient is the weighted softmax sum of scenario derivatives, each
chained by its affine coefficient c. The worst scenario is reported
separately; a decrease in the smooth objective is not a guarantee
that the worst objective decreases on every step.

Reuse the nominal area-weighted projection and Armijo backtracking.
If any trial scenario mode is insufficiently separated, the entire
trial is rejected. The initial design must be valid in all scenarios.
Native failure to converge is not replaced by an estimated result.
A scenario-evaluation budget prevents partial-set line searches and
retains the last accepted design. The result explicitly distinguishes
projected stationarity, iteration limit, line-search failure, and
scenario budget. This is local projected descent in the declared
relaxation, not a certified global optimum or full-wave/vector design.

Example:
```cpp
toxal::optics::RobustScalarCavityLayoutOptions2D options;
options.nominal.high_material_area_fraction=.4;
options.scenarios={{.8,3.2,.35},{1.,4.,.4},{1.3,5.,.46}};
options.smoothing_temperature=.001;
auto result=toxal::optics::optimize_robust_scalar_cavity_layout_2d(
    mesh,options,eigen_options);
```

The finite scenario experiment compares nominal-only and robust designs
using independent assembled generalized eigenvalues, gradient and
feasible finite differences. Both designs are also evaluated on a
separate doubled-resolution mathematical mesh. Any improvement is
limited to those declared scenarios and meshes; no general uncertainty
bound outside the set, binary layout, fabrication, or device claim.
