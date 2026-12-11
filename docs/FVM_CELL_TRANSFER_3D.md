# Conservative Cartesian cell transfer

Use `toxal::fvm::transfer_cell_averages_3d` to put a prescribed volumetric
heat source on a different orthogonal grid over the same physical box.
Both grids use explicit x/y/z faces in metres and x-fastest cell order.
The destination field is a signed cell-average density, not a cell total.

For source cell `i` with average `q_i` and destination cell `j`,

```text
q'_j = sum_i q_i * volume(source_i intersect destination_j) / volume(destination_j)
```

With both grids covering the same box, the overlaps partition each source
cell so `sum_j q'_j V'_j = sum_i q_i V_i` up to roundoff. Touching faces have
zero overlap. The implementation constructs compact one-dimensional overlap
lists with linear sweeps, then traverses their local tensor products. It does
not build a dense matrix or a sparse three-dimensional transfer matrix.
It holds the input and output fields plus one-dimensional overlap lists;
time scales with the number of overlapping cell pairs.

```cpp
#include <toxal/fvm/conservative_cell_transfer_3d.hpp>
#include <toxal/fvm/transient_heat_3d.hpp>

// Same 1 m cube; two source cells split at x = .25 m.
const toxal::fvm::CartesianCellFaces3D src{{{0,.25,1},{0,1},{0,1}}};
const toxal::fvm::CartesianCellFaces3D dst{{{0,.5,1},{0,.25,1},{0,1}}};
const std::array<double,2> source_W_m3{10.,2.};

toxal::fvm::TransientHeat3DProblem p;
p.spatial.nx = 2; p.spatial.ny = 2; p.spatial.nz = 1;
p.spatial.width_m = p.spatial.height_m = p.spatial.depth_m = 1.;
p.spatial.axis_faces_m = dst;
p.spatial.source_W_m3 = toxal::fvm::transfer_cell_averages_3d(src,dst,source_W_m3);
// Destination averages: [6, 2, 6, 2] W/m³; total: 4 W.
// Complete the conductivity, capacity, initial temperature and time controls
// before passing p to solve_transient_heat_3d.
```

This is first-order transfer of an intensive field, not nodal interpolation,
moving-mesh coupling, or arbitrary mesh intersection. For thermal state with
variable volumetric capacity, do not map temperature directly and assume
energy conservation: first define the physically appropriate energy density.
Nonmatching or partially overlapping boxes are rejected. The transfer accepts
offset boxes, but the current Cartesian heat solver expects an origin of zero.
Map a cell-integrated quantity only after dividing by source cell volume;
multiply the output by destination volume if totals are needed.

## Verification

Run `ctest --test-dir build -R toxal_fvm_cell_transfer_3d_reference`. The witness
uses closed-form antiderivatives for a three-axis signed discontinuous source.
The unit suite also verifies exact subvolume weights for a nonseparable field,
identity and coarsening, invalid geometry and data, and an insulated transient
against an independent two-volume Backward Euler recurrence. Its heat ledger
receives and stores 4 J in four equal time steps.

For the larger check, run `build/toxal_fvm_cell_transfer_3d_reference --scale`.
On Linux (AMD EPYC 9V74, one pinned logical CPU, GCC 14.2 Release), three
runs remapped 512,000 to 884,736 cells in 0.0326–0.0355 s with measured
process peak RSS 12,544 KiB. The integrated power was −3.5 W; the absolute
integral defect was 2.52e−17 W and the maximum difference from the analytic
cell-average reference was 7.25e−13 W/m³. This measures transfer only;
there is no previous Toxal transfer to compare and no speed-up claim.
