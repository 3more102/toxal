# Transient P1 tetrahedral volume-source quadrature

The public C++ problem can opt in with
`problem.source_quadrature = TransientHeatSourceQuadrature3D::DegreeThree`.
The default remains the four-point, degree-two rule. The positive, interior
eight-point rule integrates the product of a quadratic spatial source and any
P1 test function on an affine tetrahedron, up to floating-point roundoff. Only
volumetric source callbacks change: conductivity, heat capacity, face loads,
cell-only source loads and the time integration scheme keep their previous
quadrature. In opt-in mode a static callback is sampled separately from the
material, and spatial and time-varying callbacks each receive eight instead
of four evaluations per element per applicable time level. This is an
accuracy option, not a speed optimization.

## Independent discrete reference

Use the unit tetrahedron (volume 1/6), temperature rise initialized at zero,
nodes other than (1,0,0) constrained to zero rise, constant volumetric capacity
one, and an inward volumetric source Q = 2 + x² + txy. Start at t=1 and
take a step of length 1/4 with constant conductivity 1 or dynamic conductivity
K(t)=t. Discrete reference: for the only free test function x, the exact source
load at time t is 2/24 + 1/120 + t/360 using direct simplex moments. The free
mass diagonal is 1/60 and stiffness is K(t)/6. Backward Euler takes the new
source endpoint; Crank–Nicolson averages the source endpoints. With zero
initial and prescribed values, the free temperature increment is the weighted
load times the time step divided by the mass diagonal plus the scheme-weighted
new stiffness times the time step. This is an exact *discrete* reference,
not a claim of exact continuum temperatures on one element.

On Release Linux (GCC 14.2, pinned to one CPU, 768 MiB virtual memory cap),
two probe runs produced byte-identical CSV. Across the four scheme/material
combinations the four-point nodal absolute errors ranged from 7.55e-4 to
1.48e-3 K; the eight-point maximum was 5.56e-17 K. Both alternatives
integrate the *total* quadratic source exactly to reported precision and report
tiny balance residuals; neither ledger alone detects the nodal load error.
Unit tests independently evaluate all 35 barycentric monomials through degree
three, both element orientations, time endpoint sample counts, opt-in input
rejection and exact preservation for cell-only sources.

## Unresolved interface negative control

Replace Q by max(x−3/4,0), with no cell or timed term. Every point of both
rules lies below x=3/4 in this tetrahedron, so both return zero source and zero
discrete budget defect while the independent source energy is
(1/4)·(1/4)^4/24 = 4.069e-5 J. The higher polynomial degree does not fix a
subelement interface. Use a mesh aligned with the physical interface or a
conservative split/cell source assembled from the subelement geometry;
always check a reference outside the same quadrature. No Windows or vendor
runtime measurement was performed for this change.

## Reproduce

From a Release Linux build built with `cmake --build build`, from the repository
root with the static core archive in that build directory:

```sh
g++ -std=c++20 -O3 -I include \
  docs/verification/thermal-m2-source-quadrature/source_load_probe.cpp \
  build/libtoxal_core.a -o build/source_load_probe
(ulimit -v 786432; taskset -c 8 ./build/source_load_probe)
```

Select an available CPU in place of 8 on another host. The primary regression
is also in the normal unit-test executable `toxal_tests`.

The Release build passed all 651 unit tests and 103 CTest groups. Fresh
matched builds of v134 and this change produced byte-identical scientific CSV
under the default source rule for the 3,072-tet legacy cycle
(SHA-256 `e86c96d30d6a8644512049feea1fcf836eafd3695bb4b5606c0ef1c44428d132`)
and the 162-tet off-grid material cycle
(`38f4cb9731e398a4677ac97f67356899b1d82c48b992fdd37f6c50bffdae09ed`).
