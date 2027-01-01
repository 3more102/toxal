# Cell-local affine static heat capacity for P1 tetrahedral transient heat

The existing static models include one spatial callback, one cell constant,
or a continuous global nodal P1 capacity. A piecewise-affine material with
jumps at shared mesh vertices cannot in general be represented by a
single global nodal value, and a cell mean loses the spatial distribution
of heat storage. This new explicit per-cell representation supplies
four finite positive local values C_e,i (in connectivity order).
It is mutually exclusive with all other capacity choices, including
the nonlinear frozen constitutive path. Positivity of the vertex
values ensures positivity of the affine capacity within the cell.

The actual consistent mass matrix uses the existing analytic P1 cubic
moment kernel:
  M_ij = sum_k C_e,k integral(lambda_i lambda_j lambda_k).
For reference tetrahedron Jacobian magnitude J, the integral is
J * product(alpha_i!)/(3+sum(alpha_i))!, where the multiplicities sum
to three. Cell contributions are assembled into the same CSR mass
matrix and used by BE, CN, energy ledgers and fixed-mesh temporal
adaptivity. Conductivity, source quadrature and time sampling are
unchanged. New underflow of an individual positive local mass entry
fails closed. Existing representations and their defaults are unchanged;
the appended public aggregate field requires recompiling consumers.

This is static spatially graded capacity, not a time-dependent or
temperature-dependent material, and not a continuum validation.
The continuous global nodal layout is recovered exactly when the local
values agree with shared global nodal values. For a manufactured
insulated problem with source Q=C, the uniform temperature increases
at 1 K/s; this checks static and dynamic conductivity assembly branches,
BE/CN, temporal adaptivity and storage ledgers.

Reproduce:
    bash verification/experiments/transient_cell_affine_capacity_3d/build.sh /tmp/cell-affine-O2 O2
    bash verification/experiments/transient_cell_affine_capacity_3d/build.sh /tmp/cell-affine-O1 O1

The independent Python reference constructs each affine capacity mass
entry from exact Fraction factorial moments, computes the physical
basis gradients by independent exact rational inversion of each
geometry Jacobian, and assembles stiffness and source. SciPy sparse
direct solves check all fields for both BE/CN and both the new affine
model and a substitute cell-mean model. The substitute is deliberately
a different finite model, not an allegation that the cell-constant
solver has a bug. Three meshes are used (6, 48, 384 tetrahedra).
No laboratory measurements, device certification or claimed universal
performance improvement.

Actual native O2: 60/60 scoped tests (54 inherited, 6 new).
Independent checks: 1602 consistent mass entries (max absolute
2.776e-17), 1602 stiffness entries (8.882e-16), 2560 nodal time levels
(1.261e-13 K), 108 energy-ledger values (3.553e-14 J), plus 96 values
from full Fraction elimination of the 8-node time-step matrices
against the SciPy sparse direct result (2.220e-15 K). Max final
cell-affine versus cell-mean field differences were 0.013808,
0.005555 and 0.006807 K for the 6/48/384-cell synthetic layouts.
These layouts are regenerated per mesh, so this is not a continuum
convergence sequence or a universal difference between material models.
Build warnings are inherited shadowed loop variables in the nonlinear
source, not new capacity logic.
