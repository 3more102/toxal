# Reproducible paired-mesh scalar diffusion uncertainty experiment

The native P1 scalar diffusion solver on a rectangular, fully Dirichlet-
constrained domain receives independent, declared uniform multipliers on
the reference positive conductivity and nonnegative multiplier on the
reference source. The source callback can be signed; the uncertainty
model does not infer source signs or distributions. Fixed intervals
provide deterministic controls. No distribution fitting or stochastic
field/correlation assumptions are supplied.

The workflow uses SplitMix64 with the explicit 64-bit transition in the
source, rejection-sampled Fisher-Yates for the source-stratum permutation,
and 53-bit uniforms within each stratum. One sample occupies each stratum
of each parameter, with the identical sample evaluated on both meshes.
No failed solves are silently dropped or replaced. Input count, mesh
resolution and total paired nodal-solve budget are bounded before solves.

The output contains the sampled multipliers and stratum indices,
certified native linear residuals, integrated discrete area mean (exact
for the P1 interpolant), and maximum vertex value. The sample mean,
sample standard deviation (singleton convention zero), extrema and
type-7 empirical P05/P50/P95 plus strict empirical exceedance fraction
are computed separately for each mesh/observable. Signed paired
fine-minus-coarse changes and their RMS are separate diagnostics of
mesh sensitivity. They are neither parameter spread nor a continuum
error bound. Exceedance threshold applies to original observables;
paired-change exceedance uses zero to describe the sign only.

Example:
```cpp
using namespace toxal::physics;
DiffusionUQRectangle2D p{
    1, 1,
    [](double,double){return 1.;},
    [](double x,double y){return 2*(x*(1-x)+y*(1-y));},
    [](double,double){return 0.;}};
DiffusionUQOptions2D o;
o.conductivity={.75,1.25};
o.source={.5,1.5};
o.samples=128;
o.seed=42;
auto result=solve_scalar_diffusion_uq_2d(p,o);
```

Callbacks must be deterministic and finite; chosen models are evaluated
only at the native solver's quadrature/constraint sites. They are not
claimed to be positive/finite everywhere. Numeric replay is verified
under the tested toolchain; cross-platform bitwise replay is not promised.

The verification directory supplies a manufactured polynomial solution
with exact continuum mean and max, independently assembled sparse FEM
reference, integer sampling reconstruction and analytical ratio-law
statistics. Parameter uncertainty is restricted to the two assumed
uniform multipliers and this mathematical model. Observed sample
quantiles and tail estimates are not confidence bounds or physical
reliability predictions.
