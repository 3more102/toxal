# Experimental coupled planar optical/DC/thermal coupon

This model connects three native solvers with auditable source ownership.
A fixed normal-incidence passive planar Helmholtz calculation deposits
slab-average absorption into a declared nonmatching Cartesian partition.
The existing Cartesian/tetrahedron bridge then integrates that source
against the original P1 nodal basis. This optical nodal load is applied
**once**, not also added as a cell-average source. Source-free stationary
DC conduction on the identical tetrahedral mesh provides one cell-average
Joule density, added **once** to the pre-existing thermal cell source.
The stationary heat solver combines the two representations in the same
anchored weak form.

This differs from existing electrothermal (DC only), planar thermo-optic
(optical material feedback), and nonmatching optical transfer (no DC/heat
coupling). Optical material properties remain fixed. Optional feedback
is electrical conductivity alone: each specified reference conductivity
is multiplied by `1+beta*(mean(T_cell)-T_ref)`; beta is a declared scalar
relative slope per kelvin. The mean is exact for P1 nodal temperature.
The solver starts with optical-only temperature including base heat, then
uses bounded relaxed Picard iteration. Empty or zero beta performs one
staged solve. A full target requires the unrelaxed temperature and relative
conductivity defects to meet their requested tolerances. A coefficient
bound or iteration cap returns the **last consistent DC/thermal stage**,
with nonconverged status; infinite conductivity defect is an explicit
sentinel when the solved temperature violates the requested constitutive
bounds. Initial out-of-bound material, unanchored domains, inner solve
failure or numerical energy audit failure throw.

The electrical input is restricted to source-free scalar cell conductivity
and explicit nodal Dirichlet conditions. The thermal mesh must have
identical node coordinates and ordering, isotropic positive cellwise
conductivity, optional finite signed base cell heat and a physical
temperature anchor. The optical Cartesian partition must match the
constant aperture rectangular box of the thermal tetrahedral partition.
No arbitrary beam or overlapping heat transfer claim.

The per-node terminal ledger is a *weak algebraic reaction* reconstructed
from the native DC current and local P1 gradients. It checks Kirchhoff
current sum, free-equation residual and terminal electrical work against
integrated Joule heat. Terminal keys are constrained nodes, including an
explicitly constrained interior node; they are **not** individually
resolved physical face fluxes. Optical source power, deposited power,
base heat, Joule power, expected total generated heat and weak thermal
balance are all recorded independently. The audit checks absolute plus
relative limits on these quantities.

The independent reference reconstructs slab power mapping, cut tetrahedral
P1 moments, sparse DC/thermal solves and terminal reactions, a separate
fixed-point loop, continuous 1D nonlinear heat/DC shooting with the same
axial Cartesian-averaged optical heat, and exact linear optical transfer.
Use the scoped CTest `toxal_optical_electrothermal_3d_reference` and
`verification/experiments/optical_electrothermal_3d`.

This is a stationary synthetic passive coupon simulation, not arbitrary
3D optical propagation, bidirectional optical thermo-optic feedback,
temperature-dependent thermal conductivity, radiation, mechanics, physical
material calibration, experimental hardware or device certification.
