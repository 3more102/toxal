# Thermal conductivity in oriented material axes

The C++ SDK function
`toxal::model::orient_thermal_material_3d(material, axes)` wraps
an existing nonlinear heat material into global Cartesian axes.

**Convention:** columns of the 3×3 matrix R are the local material
axes written in global x/y/z components. The wrapper maps conductivity
as Kglobal(T) = R Klocal(T) Rᵀ. Pass a full-precision proper rotation.
Reflections, nonfinite values and nonorthonormal axes are rejected,
not silently normalized. Conductivity is checked for numerical positive
definiteness before and after transformation. The scalar enthalpy
callback is preserved unchanged. No mesh coordinates are transformed.

This applies to analytic and tabulated conductivity callbacks. A table
used directly is already interpreted in global axes; if its entries
instead describe local material axes, bind the wrapper once before
calling the nonlinear step.

A closed-form witness uses R = [[0.8,−0.6,0],[0.6,0.8,0],[0,0,1]]
and Klocal(T) = diag(2,7,4)·[1+0.1(T−300)]. Its exact T = 300+2x
requires q = −1.52 W/m³, y-minus outward Neumann flux
−4.8(1+0.2x) W/m² and y-plus Robin flux +4.8(1+0.2x) W/m²,
with prescribed temperature on the x-faces and insulated z-faces.
The 6-, 48- and 384-tetrahedron cases agree with that affine solution
within 2×10⁻⁷ K. The unrotated law under the same forcing misses by
more than 0.05 K on the largest witness. A patch test of an affine
field does not establish an order of convergence for a general
non-affine, temperature-dependent tensor case.

## Nonaffine spatial convergence with a real table

A separate target, `toxal_thermal_oriented_nonaffine`, uses the real SI
table reader and production orientation callback together, with the
stationary *quadratic* field T = 300 + x² on the unit cube. This isolates
spatial error: the exact solution is stationary, though the solver
takes four implicit steps of 0.05 s. The independently derived input is
q = −3.8(2+0.6x²) W/m³ with the same mixed wall types as above.
The prescribed y-minus outward flux is −4.8x(1+0.1x²) W/m²;
the y-plus Robin condition matches the opposite flux.

| Tetrahedra | L2 error (K) | H1 seminorm | Robin discrepancy (J) | Weak Dirichlet discrepancy (J) |
|---:|---:|---:|---:|---:|
| 48 | 0.044512788 | 0.28877220 | 0.03162117 | 0.01652630 |
| 384 | 0.011091644 | 0.14435699 | 0.00765851 | 0.00338103 |
| 3,072 | 0.002770745 | 0.07217175 | 0.00188459 | 0.00078415 |

L2 orders are 2.0047 and 2.0011. At the finest grid, the Robin and
Dirichlet discrepancies are 0.374% and 0.047% of their respective
independently calculated wall-energy magnitudes. The Dirichlet figure
is a weak reaction, not reconstructed physical face flux. Source and
prescribed Neumann energy match their analytical integrals within
2.3e-16 J, while assembled closure is bounded by 7.1e-13 J per step.
The unrotated negative control has 0.06421784 K L2 temperature error
and a 0.55307 J weak Dirichlet discrepancy; its discrete balance still
closes. Discrete closure alone does not validate the material axes.
This benchmark does not prove temporal convergence, general anisotropy
or accuracy for arbitrary conductivity tables.
