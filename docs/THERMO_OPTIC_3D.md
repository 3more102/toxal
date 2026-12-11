# Self-consistent 3D thermo-optic feedback

TOXAL's one-way Maxwell-to-thermal solver transfers the exactly integrated dielectric loss from each Nédélec tetrahedron into the corresponding P1 thermal cell. This extension closes the stationary feedback loop by updating the optical permittivity from the cell-average temperature and repeating both solves.

For cell c, the supported constitutive law is

$$
\varepsilon_{r,c}(T_c)=\varepsilon_{r,c}^{(0)}
+\alpha_c(T_c-T_{\mathrm{ref}}),
$$

where $\alpha_c=d\varepsilon_{r,c}/dT$ is a complex, constant per-kelvin coefficient and $T_c$ is the arithmetic mean of the four P1 vertex temperatures. Both the real thermo-optic shift and the temperature dependence of dielectric loss are supported. Updated materials must remain finite and passive for the exp(-i omega t) convention.

## Iteration

1. Solve the base stationary thermal problem without optical heating to obtain an initial temperature field.
2. Evaluate cell permittivities from the current P1 temperature field.
3. Assemble and solve the complex 3D Maxwell system.
4. Integrate dielectric absorption per tetrahedron and transfer the cell power conservatively into the thermal source.
5. Solve the stationary P1 heat problem and under-relax the temperature iterate.
6. Stop only when the maximum nodal temperature residual, relative change in total absorbed optical power, and maximum cellwise constitutive defect satisfy their tolerances, and the returned thermal field implies passive optical materials.

The result returns the final one-way coupled solve, the optical materials used for its Maxwell solve, and per-iteration residual/power history. Reaching the iteration limit returns the last finite result with `converged=false`; invalid inputs or failed inner linear solves throw.

## Constitutive closure diagnostic

The Maxwell solution uses the input temperature iterate, whereas the returned P1 thermal solution is the output of the coupled solve. The new dimensionless absolute residual is the maximum over cells of the complex magnitude of the difference between permittivity evaluated at the output cell-average temperature and the permittivity used in the Maxwell assembly. It is reported as `max_permittivity_residual` in each iteration; the positive finite `permittivity_tolerance` defaults to 1e-8. This is an additional gate, not a replacement for temperature and absorbed-power tolerances. A nonfinite material defect throws; an active output material cannot satisfy convergence, even if all residual tolerances pass.

The regression deliberately loosens the original two gates, verifies that a single iteration is not accepted, and independently recomputes the material defect from the returned thermal solution after convergence. This check does not establish mesh independence or physical validation.

## Scope and limitations

This is a stationary, one-way frequency-domain Maxwell / steady thermal fixed-point model with cellwise linear temperature-dependent isotropic permittivity. It preserves the existing thermal material and source models and does not mutate the input problem. It is not a transient thermo-optic solver, a temperature-dependent permeability/conductivity model, a Kerr/nonlinear-optical solver, or a port/PML implementation. No experimental validation or general convergence guarantee is implied; choose relaxation and tolerances for the specific material and geometry.


## Manufactured nonzero-temperature reference

A second regression isolates the temperature-dependent material update from the free-temperature fixed-point test. On a unit cube, all P1 thermal vertices are prescribed at 320 K, with $T_{\mathrm{ref}}=300$ K, $\varepsilon_r^{(0)}=2+0.6i$, and $d\varepsilon_r/dT=10^{-3}+2\times10^{-4}i$ K$^{-1}$. The expected uniform optical permittivity is therefore $2.02+0.604i$.

The cell source is manufactured as $F=-k_0^2\varepsilon_r(320)E_0$ for $E_0=(100,0,0)$, making the exact Maxwell field constant. The independent absorbed-power density is $q=\tfrac12 k_0c\varepsilon_0\operatorname{Im}(\varepsilon_r)|E_0|^2=18.4375924846$ W/m$^3$; the unit cube therefore absorbs 18.4375924846 W. The regression checks the updated permittivity in every cell, each integrated cell power, the global thermal reaction and zero energy defect. This complements the separate free-temperature nonzero-slope convergence test.


## Heterogeneous affine-temperature manufactured patch

A complementary regression prescribes the affine temperature
T(x,y,z) = 310 + 12x - 4y + 8z K on every vertex of a unit cube.
Alternating tetrahedra have reference relative permittivities
2+0.35i and 3+0.65i and slopes 0.002+0.001i and -0.003+0.002i per K.
For an affine P1 field, its exact cell average is the temperature
evaluated at the tetrahedron centroid. The manufactured source in
each cell is -k0^2 epsilon_r(T_centroid) E0, with the same global
constant electric field E0=(100,0,0). Hence curl(E0)=0 even at
material interfaces. Expected cell loss densities follow the
dielectric heating formula above; the global power is their sum
weighted by independently computed tetrahedral determinant volumes.

The regression checks every cell's updated complex permittivity and
loss density, the imposed nodal temperatures, the global heat budget,
and preservation of the original reference materials. Unlike the
uniform-temperature patch, it detects errors in the cell-indexed
material mapping and the evaluation of a nonconstant P1 temperature.
All temperatures are prescribed to isolate constitutive and conservative
transfer correctness; this is not a free-temperature equilibrium or
a validation of interface transmission for a general incident field.

### Two-way equilibrium with a free interior temperature

A second version prescribes the same affine temperature only on the cube
boundary, leaving the interior vertex free. A manufactured heat sink in each
cell cancels that cell's independently computed optical heating at equilibrium,
so the affine field solves the interior conduction equation. During iteration
the optical heating is not prescribed: the solver recomputes it from the
temperature-dependent Maxwell solution. The first heat-only state differs
measurably from the target. The regression checks the converged interior
temperature, each material and absorption value, the constitutive defect,
and zero net heat input and energy imbalance. This is a discrete manufactured
reference, not an experimental material-interface benchmark.

The same manufactured equilibrium is exercised on structured subdivisions
of two and four intervals per coordinate (one and 27 free interior vertices).
The alternating cell laws are assigned separately on each mesh, so this is
a robustness check across discrete problem sizes, not a continuum
mesh-convergence study of one fixed heterogeneous geometry.

For this larger fixture, the test allows up to 3000 optical GMRES steps
while keeping its restart window and residual tolerances unchanged. The
1000-step test budget was insufficient in a local Release run; the
production solver defaults are unchanged.
