# Scalar 2D P1 waveguide light-line classification

The native TE_Ez/TM_Hz FEM remains a scalar, lossless isotropic
reference method, not a full-vector Maxwell solver. Geometry and
wavelength are in SI units. The transverse finite-domain bounds and
symmetry/Dirichlet choices remain explicit model assumptions.

The generalized eigenproblem is assembled with dimensionless local
coordinates k0 Δx, k0 Δy and shifted by the declared cladding index
squared. This directly solves g=n_eff²−n_clad², using a material
coefficient difference (fused product/subtraction), rather than
forming large beta² eigenvalues and subtracting the light line
afterward. TE/TM material weights and the original SI modal mass
normalization are retained; the reported propagation constant remains
in 1/m. light_line_index_squared_gap exposes the directly solved
gap without subtracting rounded effective indices.

For a consistent scalar P1 triangle mass matrix the diagonal D obeys
M >= D/2, also after assembly and constraint elimination. For a
unit-M-norm Ritz vector x, the residual r=A x−g M x therefore gives
a discrete eigenvalue residual distance bound

    ||r||_(M^-1) <= sqrt(2 sum_i r_i²/D_ii).

light_line_gap_residual_bound is that computed bound, not a
continuous-model error or a global eigenvalue ordering certificate.
A dimensionless rounding margin is also used for mode selection.
A candidate whose interval overlaps either strict cutoff/material
light line is omitted, increments unresolved_light_line_candidates,
and marks the result unconverged. A resolved below-cutoff candidate
is not a bound mode. This avoids a fixed heuristic exclusion band
that previously discarded weak guiding modes and reported clean
convergence. relative_residual now refers to the dimensionless
shifted sparse pencil.

The finite window can support geometry-dependent continuum or
truncated modes. The residual bound does not prove mode count for an
incomplete Krylov projection, replace independent analytical or
mesh-convergence verification, validate physical material dispersion,
or qualify an optical device.
