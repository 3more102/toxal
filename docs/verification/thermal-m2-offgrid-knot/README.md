# Off-grid thermal material knots: measured mesh convergence

This extension of the nonmonotone 257-row manufactured witness shifts
all endpoint intercepts by 1/128 K; the spatial slope is 1/32 K/m.
Both endpoint fields now cross a material knot at x=3/4 inside an
element. The grids n=3, 7, 15 leave this plane at the same quarter-cell
position, eliminating phase alignment as the cause of apparent
convergence. All six tensor-consistent Neumann faces and three signed
physical steps are retained. The short third step exercises a genuine
source shape change in the interior of the mesh.

The independent reference clips all material intervals and exactly
integrates the piecewise-quadratic storage in x by Simpson integration
on [0, 3/4] and [3/4, 1]. The solver's element quadrature is *not*
aligned at this split. The reference prescribed temperature, component
gradient, source and integrated storage are checked independently at
each step. This witness has its own explicit allowances for quadrature
error; the uniform and aligned tests retain all their original gates
and reproduce their previous scientific CSVs byte for byte.

| n | Tetrahedra | Max analytic temperature error (K) | Max gradient component error (K/m) | Max source error (J) | Max storage error (J) | Max physical balance defect (J) | Max grouped–sequential field delta (K) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 162 | 3.531639e-06 | 1.814065e-05 | 0.01898872 | 0.01901621 | 2.749867e-05 | 1.534772e-12 |
| 7 | 2,058 | 4.773279e-07 | 7.095306e-06 | 0.001494739 | 0.001496929 | 2.190106e-06 | 1.023182e-12 |
| 15 | 20,250 | 1.041133e-07 | 2.496836e-06 | 0.0001519097 | 0.0001521597 | 2.4996e-07 | 1.136868e-12 |

From the coarsest to finest mesh, analytic temperature error dropped
by 33.92×, gradient component error by
7.27×, and independent source error by
125.00×. The measured endpoint source error slope
is 3.000 for this fixture
and phase only, not a general convergence order. Each mesh/mode
was repeated in fresh pinned Linux Release processes under a
768 MiB virtual-memory limit, with scientific CSV byte equality.
No runtime or endurance claim. No solver behavior changed.

```sh
cmake --build build --target toxal_thermal_grouped_nonmonotone
for n in 3 7 15; do build/toxal_thermal_grouped_nonmonotone "$n" --offgrid; done
ctest --test-dir build -R toxal_thermal_grouped_nonmonotone --output-on-failure
```

The n=3 case is in CTest. All 647 Linux Release unit tests and
101 CTest groups passed; the legacy n=8 default result is unchanged.
The off-grid mode rejects aligned meshes rather than mislabelling them.

## Controls: aligned knot plane and missing transverse wall flux

`--split-aligned` holds this shifted physical problem fixed but places
the x=3/4 material-knot plane on a mesh interface. With 384 and 3,072
tetrahedra, the independent total source error is zero at printed
precision in all six solver-step pairs, versus 0.01899 J on the
162-tetrahedron off-grid mesh. This confirms the integrated source is
sensitive to the location of the change within an element. The
temperature fields still have max analytic errors about 1.323e-6 K and
3.217e-7 K respectively: matching total source is not the same as
matching the element-by-element load or the nodal field. The finest
off-grid case (20,250 tetrahedra) remains numerically more accurate
than either of these coarser aligned cases. No order claim based on
this comparison.

`--cross-flux-control` compares the original affine case with correct
anisotropic flux against an intentional omission of the y- and z-face
flux pairs while leaving x-face flux, bulk source and material fixed.
Both runs still close global energy and differ by less than 2e-6 J in
audited storage. Yet on 3,072 tetrahedra the omission changes the
field by up to 4.497e-6 K and produces a gradient component error up
to 5.587e-5 K/m (correct grouped run below 3.284e-10 K/m).
The deliberately wrong case is required to fail the independent
field accuracy criterion while passing the same total-energy check.
This is why a global ledger alone cannot validate the anisotropic
boundary implementation.

Both controls ran twice per mesh with identical scientific CSVs on Linux
Release, one pinned CPU and 768 MiB virtual memory cap. The off-grid
n=3 and legacy n=8 results are unchanged; both new n=4 CTests pass.
Regression totals: 647 unit tests and 103 CTest groups. Neither
control changes solver behavior or establishes timing/endurance.
