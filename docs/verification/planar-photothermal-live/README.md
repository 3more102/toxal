# Live planar optical field → steady 3D heat, with independently meshed domains

`toxal::physics::solve_planar_photothermal_3d` is a public C++ entry point.
Set `PlanarPhotothermal3DProblem::thermal` to a steady scalar diffusion
problem and supply the optical plane coordinates, passive complex relative
permittivity per optical interval, wavelength, external refractive indices,
incident irradiance and aperture. The method solves the scalar Helmholtz
problem, audits its incident-normalized flux and absorption, computes
conservative nonmatching cell-average heat, then solves the heated problem
and returns a separate thermal weak-form power ledger. Original data are
not mutated. Optical, pre-existing per-cell, and spatial callback sources
are additive; the thermal audit reports their sum. Thermal nonconvergence
throws, so an unfinished solution cannot be mistaken for a valid field.

The same restrictions as the transfer apply: a constant-aperture domain,
normal incidence, one-way and steady state, no subcell P1 load moments and
no optical feedback. Returning the ledger is not a blanket local heat-flux
guarantee. The present convenience API copies the thermal problem to
preserve the caller's source arrays; no large-mesh memory claim follows.

## Independent validation

Two layers (transparent then absorbing), 64 optical elements, and
nonmatching 3D heat meshes with 65/129 axial partitions and 4×4/8×8
transverse partitions. The optical absorption is solved, not prescribed.
A transfer-matrix stack predicts 202.457135 µW, versus 202.027819 µW
deposited by the 64-cell Helmholtz solve (relative difference 0.2121%).
The two background sources add 2.602085 µW; the thermal solve removes
204.629904 µW at the walls. Discretization errors are separated:
temperature uses independent analytic 1D conduction for the solved
optical cell averages and the exact quadratic solution for the uniform
background, whereas transfer-matrix absorption checks the optical solve.

The coarse heat mesh uses 6,240 tetrahedra. The fine mesh uses 49,536
tetrahedra and 10,368 free thermal nodes. The fine nodal maximum error
is 0.059541 K, down from about 0.178281 K on the coarse mesh. The
fine global thermal power defect is below 1e-15 W. All reference results
are for this fixture. The solution of the refined case uses a true CG
relative tolerance of 2e-11 against its initial residual; a stricter
1e-13 cap on this fixture did not converge. The tolerance is not relaxed
automatically. Dark illumination keeps both thermal background sources;
the tests reject inconsistent aperture, short cell arrays and a forced
one-iteration thermal cap.

## Build and reproducibility

In the Linux Release build with tests enabled, 554 cases and all 18 CTest
groups passed. Three focused cases passed under ASan/UBSan with the new
coupling and transfer translation units instrumented; leaks and the
remainder of the thermal/optical core were not instrumented.
The two measured whole workflow calls were 0.0149 and 0.1413 seconds on
one Release test execution, without an A/B speed or peak memory claim.
Run `ctest -R '^toxal_unit_tests$' -V` for raw diagnostics; see the
[verified Release output](release-results.txt).

An opt-in exact P1 load integration for cut thermal elements is documented in [consistent P1 optical source](../planar-consistent-p1/README.md). The previous cell-average mode remains the default.
