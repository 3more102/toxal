# Steady thermo-optic feedback on nonmatching planar and tetrahedral grids

`solve_planar_thermo_optic_3d` closes the loop between normal-incidence
Helmholtz absorption and stationary 3D conduction. It uses the existing
one-way optical power audit and either existing thermal load projection.
The optional consistent P1 source projection and the reverse transfer use
the same cut-tetrahedron moments: an optical slab receives the volume
mean of the solved P1 temperature field, not the mean of a selection of
vertices. You may also call `average_planar_p1_field_3d` directly for signed
finite nodal fields. For any slab powers and nodal values on the same
validated aperture, the work-weighted slab means reproduce the dot
product of the nodal field with the consistent mapped loads.

For each slab i, the caller supplies a complex relative-permittivity
slope in inverse kelvin. The material law is
`epsilon_i(T) = epsilon_ref_i + slope_i*(T_mean_i - T_ref)`.
Feedback initializes at the reference temperature. Each Picard step
solves with a frozen material, averages the resulting 3D temperature,
and checks both unrelaxed temperature and material defects before any
damping. The result stores the exact optical material and slab input
used by its final solve pair, alongside solved slab means, diagnostics,
and convergence status. Tiny damping does not turn an unresolved field
into a success. An active (negative loss) or nonfinite material,
nonpositive temperature, invalid aperture and inner solver failure are
not treated as iterative convergence. The one-way API is unchanged.

## Measured check and limits

A 64-interval optical mesh heats a lossy two-layer dielectric in a
roughly 0.95 μm cube. Both z faces are prescribed 300 K. The interior
thermal planes use z subdivisions 33 or 129, neither matching the
63 interior optical planes. Cell and callback background heat remain
additive. A separate reference iterates the same optical discretization
against exact piecewise-quadratic 1D conduction. The reference integrates
each slab temperature independently, including the analytical parabola
for uniform background heat; it does not invoke any tetrahedral solver or
transfer code. This is independent heat and feedback verification, not
an independent comparison of the optical discretization itself.

| Tetrahedra | Free temperatures | Max slab mean error (K) | Absorbed power (µW) | Heat balance defect (W, absolute) |
|---:|---:|---:|---:|---:|
| 792 | 288 | 0.03098073 | 202.708822 | 1.694e-16 |
| 3,096 | 1,152 | 0.00154158 | 202.709714 | 3.233e-15 |

The reference absorbed 202.709777 µW. The one-way fine result was
202.027819 µW, so the closed loop raised absorption by 0.681895 µW for
this specified temperature law. Both 3D runs needed 16 Picard pairs,
with a final max temperature defect about 3.28e-7 K and the in-test
permittivity gate 1e-8. The fine case took 0.223 s in one Linux Release
witness; this is not a timed A/B comparison. The reference held transverse
subdivision fixed while refining z: no general FEM convergence order is
inferred. A signed affine field test and adjoint load/mean identity
exercise nonmatching geometry independently from this optical example.

Run the Release unit group with
`ctest --test-dir build -R '^toxal_unit_tests$' -V`.
This capability does not cover full 3D Maxwell on nonmatching domains,
transient feedback, oblique incidence, spatially varying aperture, or
global convergence of strongly nonlinear materials.

Linux GCC 14.2 Release passed 564 tests and all 18 configured CTest
groups (examples off). ASan/UBSan passed all 18 focused tests with
instrumentation on the two changed physics sources and test sources;
leak checking was disabled. No native Windows run was made.
