# G2T02 — conservative Cartesian optical heat to tetrahedral P1 bridge

Exact public base 3more102/toxal commit4fb27c9f09b0ed665d3190a391f41fe014cf5edc,
tree6bb46251c75b9f27cdb414ecf8e1dcaae7b7e28f; five relevant remote native
blob IDs directly confirmed. Independent scoped patch; no remote writes
or physical measurements/certification. Distinct from existing axial-plane
projection and Cartesian-to-Cartesian averaging, and Case117 planar cache.

## Actual algorithm and scope
Generic declared nonnegative Cartesian source density is piecewise
constant over x-fast nonuniform 3D cells. The native transfer function
maps to tetra element cell-average diagnostics and exact P1 consistent
nodal loads (choose one, not both). Clips original tetra convex faces
against six source box planes, carries original barycentric coordinates,
fans positive volumes from internal centroid in reference tetra space.
Computes exact volume and P1 moments in real arithmetic on intersecting
polyhedra, with an all-contained fast path. Enumerates bbox candidate
source cells only, no dense matrix/Monte Carlo/sampling/extrapolation
or source-load renormalization. Validates mesh and boundary faces on
the rectangular source box, every tetra coverage and P1 quarter-volume
moments, each source cell coverage including dark cells, nonnegative
finite loads, total rounded cell-average and nodal power, and normalized
first moment conservation. Rejects unresolved numerical geometry,
holes/mismatched exterior, nonfinite or negative sources.
The caller must supply an actual conforming partition of the same box;
face/volume checks are not a general global arbitrary overlap proof.
Complexity O(bbox candidate pairs) local clipping and O(source cells +
mesh vertices + mesh elements) output/audit storage. No optical beam
reconstruction or material/geometry outside documented scope.

The wrapper invokes existing audited native planar Helmholtz and
Cartesian optical heat projection, then maps that Cartesian piecewise
constant source to tetra P1 loads for native steady thermal solve.
The intermediate Cartesian averaging is retained intentionally;
the new bridge does not invent within-source-cell optical information.
Separate 3D declared non-optical pattern demonstrates all-axis cuts.

## Numerical verification
18 cases/pass: box tetra grids 2³/4³/8³, regular and skewed internal nodes,
3 source conditions: declared xyz nonuniform heat, declared axial
piecewise source, native live optical (64 slabs at650nm, two illustrative
passive materials, 2e8 W/m², box side2^-20m). All use nonmatching irregular
3×3×3 Cartesian source grid, constant thermal k1.7 and 300K at axial walls.
Native mapped fields and solved temperatures. 5,286 node rows/21,024
tetra rows/pass, 46,176 native bbox candidate pairs, 42,444 positive
native numeric intersections; independent halfspace/ConvexHull counts
42,264 above its rank/point tolerance, does not claim identical
tiny-overlap classification. Aggregate independent coverage/load
agreement is at roundoff. Independent halfspace intersections enumerate
3 active planes from ten constraints, data is not generated from native
clipper. Separate SciPy sparse P1 stiffness/solve.
Max relative nodal-load1.42e−15, cell-average density5.98e−16,
coverage1.77e−15; thermal solution max difference6.35e−9K.
Native maximum source volume defect2.74e−17, tet volume2.17e−19,
normalized first moment2.43e−17; max thermal wall relative3.41e−12.
Independent axial piecewise-constant Green solution nodal RMS
.031369→.010344→.002564K (2→4→8), optical Cartesian source
.214991→.062352→.015584K (~13.8x). These are spatial narrowing
errors under ideal assumptions; not general physical tolerance.
Optical absorption vs separate exact transfer characteristic matrix
maximum absolute fraction error.002950, independently integrated
Cartesian optical densities relative9.97e−17. No claim full 3D EM.

Native scoped 3 new tests on final O2/O1 and fresh patch (uniform
exact nodal moments, skew/nonmatching xyz, each source coverage,
dark/invalid/geometry rejection, audited live thermal coupling).
21 original planar and Cartesian optical tests on both profiles.
Native repository CMake Release full core+dedicated bridge test target
final CTest1/1 (three test-framework cases), not full suite.
Five final native runs (O2/O1 dependency builds twice each with
exact final TU rebuilt, independent fresh applied patch actual TU
linked with exact unchanged clean dependencies) =90 final configs,
212,220 native positive intersections. All scientific CSVs/VTK
identical byte for byte across five, also exact previous independent
oracle probe raw. Probe used actual earlier source before additional
rounded cell-average total audit, same science output verified. A
transient development test/header mismatch occurred during attempted
public field addition; field was removed, private guard retained,
source rebuilt, and final new and old tests pass; historical pilot
logs are not counted as qualified tests. Exact final source tested.
Pristine compile-red confirms new header absent. No physical test.

Measured projection time for18 cases/run O2 .252/.382s,
O1 .335/.358s, fresh .532s shared host; thermal timing separately
saved. Whole process RSS8064KiB (recorded runs), not isolated mesh
allocator. Largest 3072 tets,729 nodes,27 source cells; output/audit
arrays linear; no dense overlap matrix. VTK729 points/3072 tets,
22,077 direct raw coordinates/connectivity/scalars verified exactly.
Three plots personally visually inspected.

## Replay
On exact public parent checkout:
```sh
git -C /path/to/toxal apply "$PWD/candidate.patch"
bash build.sh /path/to/toxal build-O2 O2
bash build.sh /path/to/toxal build-O1 O1
bash run_driver.sh /path/to/toxal build-O2 O2
bash run_driver.sh /path/to/toxal build-O1 O1
OPENBLAS_NUM_THREADS=1 python oracle.py build-O2/run1 analysis
python vtk_audit.py build-O2/run1
```
The supplied plots.py uses the verified probe/run and probe-analysis
layout; to reproduce from the final run make those paths point to
build-O2/run1 and analysis respectively. CMake target
toxal_cartesian_tetra_heat_3d_tests. Raw scientific CSV, VTK, exact
source/patch, independent oracle, native tests, repeat hashes, timing,
source provenance, and plot files included.
