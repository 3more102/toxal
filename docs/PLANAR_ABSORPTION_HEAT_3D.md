# Planar optical absorption as a 3D thermal load

The planar Helmholtz FEM solver returns an incident-power fraction
`A_i` per optical cell. For physical irradiance `I` (W/m²) over
a uniform transverse area `S` (m²), the power deposited in slab `i`
is `P_i = I S A_i` (W). The 3D transfer assigns a constant source
`q_i = P_i / V_i` (W/m³) to the tetrahedra in that slab, so their
integral recovers `P_i` without averaging across optical interfaces.

```cpp
const auto optical = toxal::optics::solve_helmholtz_1d(
    wavelength_m, incident_index, exit_index, z_planes_m, epsilon);
const auto load = toxal::physics::project_planar_absorption_heat_3d(
    thermal.mesh, z_planes_m, optical.cell_absorptance,
    incident_flux_W_m2, aperture_area_m2);
thermal.cell_source = load.cell_density_W_m3;
```

Use exactly shared plane coordinates for coincident thermal vertices.
The caller supplies a conforming mesh of the illuminated constant-area
aperture. The implementation checks that each tetrahedron is wholly
inside a single slab and that summed tetrahedral volumes agree with
area × thickness in every slab, including transparent slabs. A volume
check is not a geometric proof against arbitrary overlapping meshes.
A caller may add an existing per-cell source explicitly rather than
replacing it; the solver's spatial source callback stays additive.
The same source vector is accepted by the 3D transient heat problem's
diffusion input, but the reference check below exercises steady heat.

The model freezes the optical field and neglects variations of absorbed
power within a slab. It does not implement arbitrary overlapping mesh
transfer, variable beam footprints, temperature-dependent optical
properties, or a full-vector optical solve. Refining the optical slabs
reduces the cell-averaging error; merely refining within a thermal slab
does not change its prescribed optical source.

## Reference check

Two-layer normal-incidence slab: 64 optical cells, 55,296 thermal
tetrahedra, transparent front layer and absorbing back layer. A layered
optics transfer calculation independently checks total absorbed power;
an exact piecewise-quadratic planar heat solution with the same averaged
loads checks nodal temperatures in 3D. The FEM energy audit separately
integrates volumetric heat and constrained-wall reactions.

- Transfer-matrix absorbed power: 202.4571 µW.
- Helmholtz absorbed power and integrated thermal source: 202.0278 µW
  (0.2121% below the optical reference).
- Thermal wall removal: 202.0278 µW; peak FEM temperature: 318.6686 K.
- Maximum nodal difference against the planar thermal reference: 0.02706 K.

The regression also checks slab-by-slab power with unequal thicknesses,
zero illumination, and rejection of crossing tetrahedra, aperture
mismatch, negative absorption, and excess total absorption.

A separate Crank–Nicolson test switches an independently prescribed
two-slab heat pulse on for 100 ns and then off for 200 ns in an insulated
box. It restarts the dark interval from the hot nodal field, not from a
disk checkpoint. The integrated input is 22.7374 pJ. The independent
volume-average temperature reaches 316.384 K and stays there after
shutoff, while the peak falls from 323.5194 K to 317.8515 K as the heat
redistributes. This test uses prescribed optical fractions; the steady
case above exercises the live Helmholtz solve.

## Opt-in transfer between nonmatching axial grids

If the optical planes cut thermal elements, explicitly choose
`toxal::physics::project_nonmatching_planar_absorption_heat_3d` with the
same arguments. The original aligned entry point keeps rejecting
crossings and retains its per-slab constant-source semantics.

For a crossing tetrahedron of volume `V_e`, the new entry point
assigns `q_e = sum_i [(V_ei / V_e) q_i]`, where `V_ei` is the exact
geometric overlap volume in real arithmetic. The plane/tetrahedron cut
uses closed-form volumes in barycentric coordinates, treating repeated
vertex heights without perturbing the mesh. The accumulated volume
in each optical slab must match area × thickness within a relative
`1e-10`, including zero-power slabs. The transfer normalizes
`q_i = P_i / sum_e(V_ei)` only **after** this check. No coverage
extrapolation is performed. The two traversals avoid storing every
cell–slab intersection. Inputs must still form a conforming partition
of one constant-area aperture; the volume audit cannot certify an arbitrary
mesh with cancelling gaps and overlaps.

This preserves the total deposited power, not its exact location
within a crossing element. The source in each tetrahedron remains
piecewise constant. In particular, the individual P1 nodal load moments
are not exact integrals of the discontinuous source; refine the thermal
mesh at a sharp optical interface when local temperature matters.
This is not general transfer between two three-dimensional meshes.
No new Windows or commercial solver benchmark was run.

### Independent nonmatching checks

1. Closed-form beta-distribution volume fractions verify each tetrahedral
   cell average in a structured box with cuts through all three possible
   top-vertex multiplicities.
2. A skewed tetrahedral mesh with genuinely different vertex heights
   tests each of six source slabs separately. Independent determinant
   integration recovers 1 W per run, within `1e-12` W.
3. For three thermal meshes and non-coincident optical interfaces, an
   independent twice-integrated heat equation predicts temperatures.
   Both integrated thermal power and wall removal match 42 W within
   the audit tolerances. Measured nodal deviations:

| Tetrahedra | Maximum temperature-rise error |
| ---: | ---: |
| 408 | 0.015503 K |
| 3,168 | 0.007304 K |
| 24,960 | 0.002934 K |

The decreasing differences demonstrate refinement for this fixture only,
not a general convergence-order claim. These nonmatching tests prescribe
the absorptance; the earlier aligned reference still exercises the live
optical solve.

### Implementation cost

Transfer-only timing on Linux Release, Intel Xeon Platinum 8573C,
one pinned logical CPU, 196,608 cells, 32 optical slabs, six repetitions
with rotated order: aligned-only median 0.104 s, nonmatching entry point
on the same aligned geometry 0.111 s, nonmatching entry point with the
interior source planes shifted by one quarter of a thermal layer 0.159 s.
The benchmark includes mesh and load validation, but not an optical or
thermal solve. Each run recovered the 12 W input within 1e-11 W. A distinct
shifted source is not an apples-to-apples speed comparison with the old
aligned-only method. See [raw measurement](verification/planar-absorption-nonmatching/projection-benchmark.csv).

The Release suite passed 551 tests and all 18 configured CTest groups.
Eight focused tests passed with the transfer translation unit instrumented
by ASan+UBSan; leak detection and other translation units were not instrumented.

The public end-to-end steady solver and live optical evidence are documented in [Planar photothermal 3D](verification/planar-photothermal-live/README.md).

## Reusable cut-cell geometry for repeated coupling

For recurring optical source and reciprocal slab-mean evaluations on unchanged
meshes, construct an immutable geometry snapshot once:

```cpp
const toxal::physics::PlanarP1Transfer3D transfer(thermal.mesh, z_planes_m, area);
const auto deposited = transfer.project(absorptance, irradiance, true);
const auto means = transfer.average(temperature);
```

Set `PlanarThermoOptic3DOptions::reuse_transfer_geometry = true` to use this
snapshot throughout the native two-way Picard solve. The default remains the
original streaming implementation. The cache stores exact slab fractions
and four P1 moments for each actual intersecting cell/slab pair, with original
element and slab ordering. It does not store a dense cell-by-slab matrix.
Geometry validation, moment positivity, slab volumes, load positivity/range,
and total assembled load checks remain active. This mode validates all P1
moments eagerly, including initially transparent slabs; unresolved geometry
throws rather than bypassing these checks. A snapshot must be reconstructed
when physical geometry changes. The increased memory cost is deliberate:
O(number of actual intersections + cells + slabs), avoiding repeated
intersection calculation during coupled iteration. This does not change the
optical/thermal model or its convergence criterion. It does not establish
general geometry coverage beyond the existing constant-aperture partition
contract.
