# Conservative Cartesian-cell to tetrahedral P1 heat transfer

The native project_cartesian_tetra_heat_3d API maps a declared nonnegative
piecewise-constant volumetric heat field (W/m³) on a nonuniform Cartesian
source grid, x-fast order, into either:
* a conservative average density per tetrahedral element, or
* consistent assembled P1 nodal loads in thermal mesh-node order.

Do not add both to the same thermal problem. The latter integrates the
original four tetrahedral P1 basis functions over the exact source-side
overlap, preserving source power and first moments in all three axes.
It is distinct from aligned-grid FVM cell transfer and planar z-only
optical cut moments.

The tetrahedral mesh must be a conforming partition of the same
rectangular box. Native mesh validation is applied and every exterior
boundary face must lie on an actual Cartesian box side; interior holes
or disconnected exterior faces reject. Per-source-cell and per-tetra
volume coverage is independently audited, including zero-source cells.
This is not a general global pairwise overlap or arbitrary CAD geometry
certificate; the mesh partition requirement remains a caller contract.

The algorithm normalizes Cartesian coordinates, enumerates only source
cells in each tetrahedron bounding box, clips the tetrahedron against
the six axis-aligned source-box planes using convex polygon faces and
caps. Every clipped vertex carries the four original barycentric
coordinates. Faces fan into tetrahedra from an interior centroid.
Absolute reference determinant gives each subvolume fraction and
affine P1 shape means give exact (in real arithmetic) load moments.
A whole tetrahedron inside one source cell uses its exact fraction
and four quarter-volume moments directly. There is no Monte Carlo,
quadrature sampling, mesh extrapolation or artificial volume
renormalization. Zero-volume intersections are ignored; unresolved
nondegenerate geometry, finite-range problems and failed volume/moment
coverage checks throw. Numeric coverage and normalized first-moment
relative tolerance 1e-10. Positive density, power and nodal moments
are verified and unrepresentable positive outputs reject. Extra
storage is linear in source cells, tetra elements, and mesh nodes;
clipping work is proportional to bounding-box candidate pairs
(with constant-size convex cuts), not dense all-pairs storage.

The native project_cartesian_optical_tetra_heat_3d wrapper uses the
existing audited planar Helmholtz optical solver plus conservative
Cartesian projection, then the exact new P1 bridge. The resulting
assembled load can be used directly by
solve_scalar_diffusion_3d_with_assembled_load. The Cartesian source
cell averaging remains an explicit modeling approximation; this
wrapper does not recover subcell optical gradients or arbitrary
three-dimensional optical absorption/illumination. The generic
transfer can use externally supplied nonnegative 3D source
densities but does not infer their optical origin.

Numerical tests compare exact independent box/tet halfspace intersections,
constant and nonuniform source first moments, independent FEM assembly
and ideal one-dimensional conduction limits under refinement; no
fabrication, physical material or hardware certification is claimed.
