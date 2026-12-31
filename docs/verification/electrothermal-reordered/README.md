# Stationary DC Joule heating on independently numbered matching meshes

This is one-way resistive (DC conduction) heating, **not** electrostatic stored
energy converted to heat. Given electrical conductivity sigma > 0, the P1
field E = -grad(V) and J = sigma E give cell dissipation q = E dot J.
The stationary thermal equation uses the original thermal base source plus q.
No AC dielectric loss, temperature feedback, mesh interpolation, device
qualification or physical measurements are claimed.

By default the API still requires identical node and element ordering.
Call `solve_one_way_electrothermal_3d(problem, electrical_options,
thermal_options, ElectrothermalMeshMatch3D::ExactReordered)` to opt in.
This checks both mesh geometries, creates an exact coordinate-to-node
bijection, and matches tetrahedra by unordered sets of mapped vertices;
duplicate/coincident vertices or cells and differing connectivity/coordinates
are invalid. Floating-point coordinate equality is exact (including equality
of +0 and -0), not a tolerance. This mode does not attempt to match remeshed
domains. Geometry matching is O(N log N + M log M) time and O(N + M) storage
for N vertices, M cells, independent of potential or temperature data.

The new result field `thermal_to_electrical_cell[i]` records the corresponding
electrical cell index for each thermal cell. Electric fields, current and
Joule densities retain electrical order. Thermal base source, material,
boundary conditions and solved temperature retain the supplied thermal order.
The mapping is applied once to the additive source. The nonlinear and
transient feedback methods retain their existing strict identification
requirements; reordered matching is restricted to this one-way entry point.

## Reproduction
Build installed TOXAL::Core or use the documented CMake build and compile
`verification/experiments/verify_electrothermal_reordered_3d.cpp` linking the
native library. Pass a fresh existing output directory as sole argument.
The Python companion script takes the same directory, independently assembles
tetrahedral stiffness matrices with NumPy/SciPy, solves electrical and thermal
Dirichlet systems with sparse direct factorization, and compares the
piecewise exact 1D solution. It uses the raw native arrays, not screenshots.
No Python results are used in the native solver.
