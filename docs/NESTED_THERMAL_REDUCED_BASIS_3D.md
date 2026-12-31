# Nested uniform mesh thermal reduced basis and residual-greedy enrichment

The existing native affine stationary P1 thermal model is unchanged:
positive isotropic cellwise affine conductivity, nonnegative affine cell
source, zero-rise anchors and insulated unassigned boundaries. This API
trains on a coarse mesh, refines it one conforming uniform level, and
trains a new fine reduced basis without solving every fine snapshot.

The caller declares the outward-oriented Dirichlet triangular faces;
their vertex union must exactly equal the coarse anchors. Fine anchors
are the emitted child-face vertices, not a guess that every edge joining
two anchors is Dirichlet. Fine vertex and element counts are checked
against budgets before allocating child geometry (unique coarse edges,
eight children per tetrahedron). All affine cell modes and parameter
ranges are inherited by actual native parent-element mapping. A local
parent-volume check rejects a failed transfer; it is not a certificate
for arbitrary geometry or material interpolation.

Coarse full native snapshots produce a two-pass Euclidean basis.
Native P1 midpoint prolongation maps basis vectors to the fine mesh
and two-pass reorthogonalization removes dependent directions there.
All fine affine operators assemble once. Each greedy round predicts
on the entire declared training list and records residual norm and limit
for every point. The largest failing residual/limit ratio among not-yet
attempted points selects a full fine native solve. If independent, the
snapshot enriches the basis and only reduced projections are rebuilt.
Ties are deterministic in input order. Failed rank enrichment does
not imply residual success. The final row explicitly records one of:
all finite training residuals accepted, fine solve budget, rank budget,
or unresolved after all failing candidates attempted. A zero fine-solve
budget yields transfer-only predictions and an honest stop decision.

The finite training test is not an error bound, parameter-box guarantee,
continuum guarantee, or physical verification. Heldout test residuals
and independent actual fine FEM errors must be evaluated separately.
The direct all-fine model may be more accurate at greater cost.
Refinement, coarse solves, full affine assembly, per-round prediction
sweeps and projection rebuilding all carry real overhead. No universal
speed guarantee.

See verification/experiments/nested_thermal_reduced_basis_3d for native
driver and independent sparse P1 assembly and cross-mesh barycentric
checks, reconstruction of the greedy decisions, and heldout references.
