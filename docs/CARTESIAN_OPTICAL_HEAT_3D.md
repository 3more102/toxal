# Planar optical heating on a Cartesian thermal grid

`toxal::physics::project_cartesian_optical_heat_3d` produces a volumetric
heat source from the existing normal-incidence 1D optical Helmholtz solution.
Use it with a steady or transient 3D Cartesian thermal problem when the
entire constant-aperture cross section sees the same incident irradiance.

1. Specify the optical planes (metres), one passive complex relative
   permittivity per optical slab, the vacuum wavelength, two real exterior
   indices, and irradiance (W/m²). The optical solve uses the same discrete
   flux and absorption checks as the tetrahedral photothermal path.
2. Specify the thermal x/y/z face arrays. The first and last z coordinates
   must match the optical extent exactly; all internal planes may differ.
   The illuminated area is inferred from the rectangular x/y extent.
3. Each optical slab deposits irradiance times its cell absorptance divided
   by its thickness (W/m³). The [conservative remapper](FVM_CELL_TRANSFER_3D.md)
   transfers that source to the thermal cells in x-fastest order.
4. Add the returned `cell_density_W_m3` to any existing background source
   in `SteadyHeat3DProblem::source_W_m3` or the transient `spatial` problem.
   The optical source is not a surface boundary condition. The returned
   incident and absorbed powers are in watts over the stated aperture.

This is a source-construction step, not a thermal solve or a two-way coupled
iteration. It assumes planar, normal-incidence, uniform illumination, passive
materials and a piecewise-constant optical heat density inside each optical
slab. It does not support arbitrary beam profiles, polarization-dependent
oblique heating, reflection changes with temperature, or general mesh
intersection. An optical power audit checks the discrete solution; refine
the optical mesh to test physical accuracy. The remapper cannot recover
spatial structure smaller than an optical or thermal cell.

## Reproduce the checks

Build with tests enabled and run:

```sh
ctest --test-dir build -R toxal_cartesian_optical_heat_3d_reference
build/toxal_cartesian_optical_heat_3d_reference --scale
```

The independent homogeneous-layer stack model checks the absorbed power and
the effect of optical refinement. A separate all-interval integration checks
the average source in every thermal cell and the integrated power. The unit
suite also checks a 24-cell, four-step insulated transient, including an
additive background source, against the expected energy and mean temperature.
Zero irradiance produces zero deposited heat. Mismatched domains, nonmonotone
faces, negative irradiance and optical gain are rejected.

On Linux (GCC 14.2 Release, Intel Xeon Platinum 8573C, one pinned logical
CPU), the scale witness coupled 256 optical slabs to 893,952 thermal cells.
The optical solve, audit and transfer took 0.0418–0.0464 s in three runs;
whole-process peak RSS was 8,704 KiB. This does not include a thermal solve.
Integrated power differed from the audited optical loss by 9.66e−20 W.
The total optical absorption error against the analytical layer-stack model
decreased from 0.0533% (128 slabs) to 0.0133% (256 slabs). A deliberately
10%-too-low source failed both the local-source and power-conservation checks.

## Runnable transient example

Build with `TOXAL_BUILD_EXAMPLES=ON` and run:

```sh
build/toxal_cartesian_photothermal_3d ledger lit > energy.csv
build/toxal_cartesian_photothermal_3d profile lit > final_profile.csv
build/toxal_cartesian_photothermal_3d profile dark > dark_control.csv
```

The example is also installed in the build's configured binary directory.
It heats an insulated, approximately 0.95 µm-thick slab with two optical
materials. Irradiance turns on at 0.50 ns and off at 2.25 ns. The heat solver
takes eight Backward Euler steps of 0.50 ns; it integrates the partial pulse
in the fifth step. The profile CSV contains z intervals, the full-light
volumetric source and the final temperature at the transverse center.
Optical properties do not vary with temperature.

On Linux the final simulated profile spanned 300.000008–300.603857 K
and matched an independent 1D implicit reference to 2.28e−13 K for this
discrete setup. Total injected energy was 2.12552e−12 J; the insulated slab
retained it within numerical roundoff. The independent optical layer
matrix gave 1.21474 mW versus the simulated 1.21458 mW at full irradiance.
These checks are numerical references, not measured material parameters.
Run `ctest --test-dir build -R toxal_cartesian_photothermal_3d_example` to
check both light and dark cases plus invalid CLI arguments.
