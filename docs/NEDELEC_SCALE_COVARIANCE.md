# Affine-dilation verification for passive tetrahedral models

For uniform dilation of a valid affine tetrahedron by L, volume scales as L³,
P1 gradients as L⁻¹, oriented Nedelec curls as L⁻², edge mass as L,
and curl-curl stiffness as L⁻¹. The pre-existing raw curl dot product can
overflow or underflow before multiplication by volume, although the resulting
integral is representable. Extreme geometry now distributes sqrt(volume)
over the two factors before their inner product; the ordinary arithmetic
path is unchanged. Nonpositive/nonfinite direct element volume is rejected.
The mesh and other operators retain their existing admissible ranges; this is
not an arbitrary-condition-number or arbitrary-magnitude guarantee.

The native regression checks the exact unit-cell integral under dilation.
The external evidence driver separately exercises passive homogeneous
thermal conduction, electrostatics and lossy Maxwell manufactured solutions.
With a constant potential/temperature difference, electrostatic stored energy
divided by L is constant; with vacuum wavenumber 2.3/L and electric field
proportional to 1/L, Maxwell edge circulation is invariant. These are distinct
ideal mathematical test problems, not a coupled device or experimental
validation. Extreme lengths are floating-point stress coordinates, not
physically credible objects. No fullwave, hardware, fabrication or general
physical certification is implied.
