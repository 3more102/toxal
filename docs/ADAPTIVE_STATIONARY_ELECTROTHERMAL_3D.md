# Stationary electrothermal adaptive mesh experiment

Use `solve_adaptive_stationary_electrothermal_3d` from
`toxal/physics/adaptive_stationary_electrothermal_3d.hpp` with a declared
one-way stationary DC-conduction-to-heat problem on a common tetrahedral
mesh. No temperature-dependent material feedback is implied.

Each field has an absolute and relative indicator target: the maximum
of its own absolute tolerance and initial indicator times its relative
tolerance. The estimators use distinct units and are never added
directly. Optional energy scaling is available under the existing
positive scalar, cellwise material estimator contract. For each field
whose current indicator exceeds its target, take its independently
ranked Dörfler prefix and union the marked elements. A field already
meeting its target contributes no marks.

The exact native marked-edge closure count gates the node/element
budget before child geometry allocation. A budget stop keeps the
last accepted mesh and results. The stop reason distinguishes joint
tolerance, mesh budget, refinement limit, and no marks. Both physical
models and their declared boundary conditions transfer using the same
native parent map. The last accepted transfer includes diagnostic
linear nodal prolongations (not a solver warm start). Parent volume and
cell-source integral conservation are audited. The old cellwise Joule
source is prolonged for a conservation witness only: fresh electrical
solve on the accepted child mesh recomputes Joule dissipation, without
double counting it in the original thermal base source.

Example:
```cpp
toxal::physics::AdaptiveStationaryElectrothermalOptions3D options;
options.electrical.relative_tolerance = 0.3;
options.thermal.relative_tolerance = 0.25;
options.maximum_elements = 20000;
const auto report =
    toxal::physics::solve_adaptive_stationary_electrothermal_3d(problem, options);
```

`verification/adaptive_stationary_electrothermal_3d` contains a benign
manufactured unit-cube experiment and independent Python/SciPy matrix,
energy, parent-volume, marking and analytic error checks. Build the
driver against the Toxal core with C++20; run it to produce the raw CSV
and run `python oracle.py raw.csv metrics.csv`. This example does not
imply universal error reduction: indicators may be nonmonotone, and
uniform refinement outperformed the adaptive selection per cell on this
smooth test. The indicators and finite-element balances are numerical
diagnostics, not continuum certificates or hardware validation.
