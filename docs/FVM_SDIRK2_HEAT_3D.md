# Fixed-step two-stage SDIRK2 for passive finite-volume heat diffusion

The explicit API `solve_transient_heat_sdirk2_3d` reuses the existing stationary orthogonal Cartesian spatial model: scalar or axis-diagonal conductivity, fixed positive volumetric heat capacity, signed cell source, temperature/convection/prescribed outward flux boundaries, and optional source and wall-flux schedules. The legacy scheme selector must remain at default BackwardEuler; existing BE/CN and adaptive methods are unchanged. This is a linear conduction-only model, not advection, nonlinear material or physical validation.

For M diagonal capacity and passive conductance matrix K, the semi-discrete equation is M T'=B−K T. Define gamma=1−1/sqrt(2), beta=1−gamma. Two implicit stage increments r_1, r_2 solve the same matrix M/dt+gamma K:

    (M/dt+gamma K) r1 = B−K T_old,
    Y1=T_old+gamma r1,
    base=T_old+beta r1,
    (M/dt+gamma K) r2 = B−K base,
    T_new=base+gamma r2.

The method is stiffly accurate and L-stable; for scalar z=−lambda dt its stability function is (1+(1−2gamma)z)/(1−gamma z)^2. It damps high-frequency modes that Crank–Nicolson may retain, but can still change sign and does not guarantee positivity. Smooth semidiscrete constant-load convergence is second order; discontinuous schedules are converted to the existing interval-average loads, preserving integrated load but not the unresolved temporal trajectory. Exactly align load switches to step boundaries for standard piecewise smooth accuracy.

The native factor/hierarchy is constructed once and reused across both stages and all steps. Neither failed solve nor failed final energy gate updates accepted temperature/ledger. Actual stored energy uses final returned double temperatures and fixed capacities; outward face rate is beta times stage-one flux plus gamma times final stage flux, together with interval-mean prescribed outward load. Native ledger reports domain/cell defect and both stage linear iteration counts summed. Numerical closure is a check on the discrete step, not a continuum or physical error certificate.

The experiment compares all three actual time integrators against independently assembled conductance matrices, SciPy dense stage solves and exact semidiscrete exponential propagation of the same interval-averaged loads. Its synthetic material values and schedules are illustrative only.
