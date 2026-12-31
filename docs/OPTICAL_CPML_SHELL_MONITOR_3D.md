# Stagger-aware shell and finite-window CPML monitoring

The underlying homogeneous passive dielectric 3D CPML time update is
unchanged. The monitored entry point uses the same native state and
periodic-backed collars; it adds no source, antenna, radiation boundary
or external physical input. The fixture is an initial-state experiment.

For every requested integer-time sample, partition positive field-only
energy proxy contributions into geometric interior, one-collar-axis face,
two-collar-axis edge, or three-collar-axis corner. Classify each electric
component at its forward edge location, each scaled magnetic component
at its transverse face-center location. The declared collar includes
points strictly beyond an interior boundary; classification is geometric
even when peak damping is zero. Active history counts follow the actual
native nonzero-sigma support of each directional recursion, and may
differ from geometric sample counts.

A snapshot records epsilon*E² and (Z0 H_half)² contributions times
cell volume/2, grouped by shell. These add to the native instantaneous
field-only positive proxy. H remains staggered in time and space;
this is not a collocated energy density, CPML energy balance, volume
fraction or absorbed energy. Raw history sums of squares are separately
reported, neither weighted physical energy nor added to the field proxy.

The explicit monitor window includes both integer endpoints. Its every-
step discrete trapezoidal integral is independent of requested snapshot
stride. Retained snapshots are start, stride multiples from start, and
end. Sparse trapezoidal integral and absolute difference are provided.
For each interval with skipped integer samples, the exact discrete
trapezoid average and sparse endpoint average lie between the minimum
and maximum observed proxy values in that interval. The interval error
is bounded by duration*(maximum-minimum). Summing interval bounds
gives a conservative a posteriori discrete sampling bound (plus
floating-point reduction allowance, not rigorous directed arithmetic).
For adjacent steps no range term is needed. This is not a continuous-
time quadrature bound, a total-reflection coefficient, a Lyapunov
estimate or any physical absorption certificate.

Example:
```cpp
auto monitored = toxal::optics::solve_monitored_optical_fdtd_cpml_3d(
    grid, dt, profile, initial, 180, {0, 180, 10});
```

Integer-window endpoints, stride and sample budget are validated.
Window of zero duration returns its one state snapshot and zero integrals.
The algorithm performs every-step O(N) shell reduction inside the
window, with memory histories reduced only at recorded snapshots; stored
output is O(number of retained snapshots). This is extra work compared
to the unmonitored path; sparse retention does not skip the field-only
reduction. The numerical experiments demonstrate that window or stride
choice can strongly affect inferred fractions, and validate the bound
against an independent full-state NumPy recurrence. No physical
validation or general stability claim is implied.
