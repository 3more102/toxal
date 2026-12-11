# Consistent steady P1 optical source across nonmatching planes

The default `PlanarHeatProjection::CellAverage` keeps the previous response.
Set `PlanarPhotothermal3DProblem::projection` to
`PlanarHeatProjection::ConsistentP1` to integrate each original tetrahedral
shape function over the actual slabs before assembly. For a local vertex
test function `N_a` the load is `sum_s q_s integral_{tet intersect s}(N_a)`
in watts. In real arithmetic the overlap and its first moments are exact:
split the one-sided cut into tetrahedra, integrate linear shapes by their
vertex averages, and subtract the two cut moments for a slab. Subtract
upper-tail moments where appropriate. The implementation rejects
out-of-range or unresolved cuts and cross-checks the moment sum against
the independently evaluated overlap volume. Zero optical illumination is
still allowed. The cell-average output remains diagnostic and must not
be added a second time.

The general steady solve and its energy audit have explicit assembled
source entry points. They add those signed loads to the original cell
and spatial sources without changing the input problem, including load
reactions at constrained nodes. The P1 option therefore does not copy
the thermal mesh to replace source density. It is not an added transient,
fully coupled or general 3D-to-3D transfer method.

## Independent checks

- On a unit cube, the known beta cross-section distribution and a
  two-point exact cubic quadrature independently give the assembled
  weight of each node. The moments also reproduce the axial centroid of
  the prescribed slab load.
- On a skewed tetrahedral cube, independently known total power and
  three linear-coordinate integrals agree within `1e-12` for each
  of four slabs powered separately.
- For live optical Helmholtz absorption on separate grids and a fixed
  6,240-tetrahedral steady heat mesh, compare against the analytical
  planar heat solution including the same two background sources. Max
  temperature error is about **0.12684 K** with consistent moments,
  versus **0.17828 K** with cell averaging (28.9% lower on this case).
  Total combined generation and removal match at 204.629904 µW; the
  consistent-load residual is below `1e-15 W`.
- Independent assembled-source tests include a signed sink on a free
  node and one on a constrained node; both appear in the energy ledger.
  A malformed load span is rejected by both solver and audit.

This improves the spatial approximation measured on the stated fixture,
not the error order or runtime of arbitrary multiphysics problems.

## Cost and verification

For transfer only on the same 196,608 offset tetrahedra and 32 slabs,
with eight rotations on one pinned Linux Xeon Platinum 8573C logical CPU,
cell-average median was 0.15383 s and consistent P1 median 0.19687 s
(28.0% higher transfer cost, neither a thermal solver runtime nor a
performance regression of the default). Both returned the prescribed
12 W. See [raw readings](projection-benchmark.csv).

The Release test build passed 558 unit cases and all 18 CTest groups.
Combined ASan+UBSan covered the updated steady solver/audit and
projection/coupling translation units in 15 focused cases. Leak
detection and the remainder of the core were not instrumented.
