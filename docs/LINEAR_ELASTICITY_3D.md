# Experimental 3D P1 isotropic linear elasticity

The public API at `toxal/physics/linear_elasticity_3d.hpp` introduces
the first **structural-mechanics** solve path in TOXAL.

## Governing model

In the small-strain regime,

- displacement `u` is a 3-component continuous P1 tetrahedral field;
- strain `epsilon(u) = (grad(u) + grad(u)^T)/2`;
- stress `sigma = lambda tr(epsilon) I + 2 mu epsilon`;
- equilibrium `-div(sigma) = f` with applied traction `sigma*n = t`.

Each cell has a constant positive Young modulus `E` and a finite
Poisson ratio `-1 < nu < 0.5`. The solver uses independent
positive bulk and shear moduli, mathematically equivalent to isotropic
Lamé parameters. Anisotropy, near-incompressibility stabilization,
plasticity, and large deformations are not claimed.

The 12×12 element matrix is assembled from the exact constant physical
shape gradients for each linear tetrahedron, with absolute Jacobian
volume. Each cell can have a constant Cartesian body-force density.
Each selected exterior triangular face can have one constant global
traction vector. Remaining exterior faces carry zero applied traction.

Dirichlet conditions prescribe selected Cartesian displacement components at
vertices. With the default all-component mask, the original rule of at least
three noncollinear fully fixed vertices per connected component still applies.
For components containing partial masks, the constraints must remove all six
rigid-body modes; the solver checks the rank of the selected translations
and rotations using scaled coordinates before assembling the stiffness. A
constraint count alone is not sufficient. Near-degenerate anchors can be
rejected. This check does not establish that a mesh with cells touching only
along an edge or at a point has no internal mechanisms.

Only global x/y/z masks are supported, not rotated roller directions or
arbitrary multipoint constraints. A vertex may have only one record and at
least one active axis; all displacement values must be finite, including
unused components.

## Public API

```cpp
#include "toxal/physics/linear_elasticity_3d.hpp"

toxal::physics::LinearElasticity3DProblem problem;
// Supply a validated tetrahedral mesh.
// Supply one {Young's modulus (Pa), Poisson ratio} per tetrahedron.
// Supply constraints removing each connected component's rigid motions.
// Example record: {node, {0., 0., 0.}, {true, false, false}}
// fixes x only and leaves y and z free.
// Optional one constant body force per element and constant face tractions.
const auto solved = toxal::physics::solve_linear_elasticity_3d(problem);
```

Outputs are nodal displacement triples (metres), per-cell six-component
**tensor** strain and stress tuples ordered `xx, yy, zz, xy, yz, xz`,
and strain energy `0.5 integral sigma:epsilon dV`. The off-diagonal
strain values are **not** the engineering shear strain `gamma=2*epsilon_xy`.
The returned linear CG result includes convergence diagnostics.

## Verification cases

The added regression tests cover:

1. A nontrivial affine displacement patch on a subdivided unit cube,
   recovering all six strain/stress components and the analytical
   stored energy.
2. Rigid translation plus rotation, showing negligible strain and
   no fictitious rigid-body energy.
3. An exact uniaxial traction benchmark at `E=100 Pa, nu=0` with
   `u_x=0.1x`, `sigma_xx=10 Pa`, and `U=0.5 J` on a unit cube.
4. Reversal of tetrahedral element winding.
5. Rejection of invalid constitutive coefficients, missing materials,
   incomplete/collinear anchors, duplicate tractions, and non-finite loads.

Validation is limited to these manufactured/discrete benchmarks; no
independent general-purpose structural solver comparison, contact,
buckling, or engineering stress certification is implied.

Run the standard Windows/Linux CI matrix and Linux
ASan/LSan/UBSan jobs before marking this feature ready for merge.

## Prescribed thermal expansion (experimental thermoelastic extension)

TOXAL now accepts a **one-way, prescribed temperature change** for
small-strain, cellwise isotropic thermal expansion. This extends the
existing elasticity assembly; it does **not** yet solve the heat equation
together with displacement or model deformation-to-heat feedback.

For every tetrahedron supply both the cell_thermal_expansion_per_kelvin
array (alpha, 1/K) and the cell_temperature_change_kelvin array
(deltaT, K). Alternatively leave **both arrays empty** to retain the
original zero-thermal-strain model. Each nonempty array must have exactly
one finite value per cell. Cooling and negative thermal expansion are valid.
Mismatches, NaNs and overflowed eigenstrains/eigenstresses are rejected.

For isotropic Lamé coefficients lambda and mu:

    epsilon_th  = alpha * deltaT * I
    epsilon_el  = sym(grad(u)) - epsilon_th
    sigma       = lambda*tr(epsilon_el)*I + 2*mu*epsilon_el
    K*u         = F_body + F_traction + F_thermal
    F_thermal[a,i] = integral 3*K*alpha*deltaT*grad(N_a)[i] dV
    U           = 0.5 * integral epsilon_el : sigma dV

The cell_strain output reports **total** displacement strain; cell_stress
and strain_energy_joules use **elastic** strain, subtracting thermal
eigenstrain. Element-constant thermal loads are integrated exactly for
linear tetrahedra.

The independent analytical benchmarks use a unit cube with E=1200 Pa,
nu=0.25, alpha=0.002/K, deltaT=5 K:

1. Stress-free expansion: u=0.01(x,y,z); all stresses and elastic energy
   vanish, whereas total normal strains each equal 0.01.
2. Fully clamped heating: u=0; sigma_xx=sigma_yy=sigma_zz=-24 Pa,
   shears vanish, and elastic strain energy is 0.36 J.
3. Reject mismatched arrays, nonfinite and overflowed thermal input.
   Explicit zero-thermal-strain input must preserve the prior behavior.

Temperature is an **externally prescribed** field, not a coupled
thermal solve. This feature makes no claim to support transient
thermoelasticity, thermal-interface equilibrium, nonlinear/plastic
mechanics, contact, large deformation or geometric nonlinearity.

## Nodal support forces and free equilibrium

Set `LinearElasticity3DProblem::recover_nodal_force_residual = true` to
request `LinearElasticity3DResult::nodal_force_residual_N`. It contains one
global Cartesian force vector per mesh vertex. On each prescribed component,
this is the support force acting **on the body**; the load transmitted to
the support is its negative. On free components, it is the uneliminated
equilibrium residual, not an additional support reaction. The result is empty when the
option is off or the linear solver does not converge.

For each vertex, Toxal subtracts the consistently integrated body and face
loads from the sum over incident tetrahedra of
`element volume × (cell Cauchy stress × gradient of the vertex shape function)`.
The stress already includes the prescribed thermal eigenstrain. This reports
consistent discrete nodal forces, not pointwise boundary traction or a
stress-reconstructed boundary pressure. Recovery needs an additional vector
of three doubles per node; no copy or reconstruction of the global stiffness
matrix is needed.

Run `ctest --test-dir build -R toxal_elastic_reactions_3d_reference` for the
analytic traction test, or `build/toxal_elastic_reactions_3d_reference --scale`
for the larger case. A rectangular solid (0.2 × 0.3 × 0.4 m) with 1,500 Pa
applied at x-max exactly offsets a −180 N support reaction at x-min.
Each nodal support force is checked against the one-third triangle-area
load, and free-vertex residuals are checked separately. Unit checks also
cover a fully clamped heated tetrahedron with simultaneous body and face
loads, inverted orientation, and an intentionally incomplete solve.

At 16,464 tetrahedra (9,450 free degrees of freedom), the largest absolute
force-component difference from the analytic nodal loads was 4.61e−12 N,
the maximum Euclidean free-node residual was 6.41e−12 N, and the axial
displacement error was 8.32e−16 m. The option did not change the displacement,
stress or elastic energy values. Three Linux Release runs (GCC 14.2, Intel
Xeon 8573C, one logical CPU) with recovery took 0.308–0.352 s per solve; the
process also ran the no-recovery control and reached 89,020 KiB peak RSS.
These timings do not isolate recovery overhead.


## Sliding-support verification

With the x-min face restrained only in x, use a full anchor at one corner
to remove y/z translation and one additional z restraint at another point
along the y-axis to remove rotation about x. This model transmits axial load
to the support but allows the analytic transverse Poisson contraction.
With Poisson ratio 0.29, the same 1,500 Pa traction case gives the exact
elastic solution `u=(t/E)*(x,-nu*y,-nu*z)` and the same −180 N total
support reaction. Run:

```sh
ctest --test-dir build -R toxal_elastic_sliding_3d_reference
build/toxal_elastic_reactions_3d_reference --sliding --scale
```

The larger case has 16,464 tetrahedra, 10,125 total components and 9,897
free components. The unit tests also verify stress-free uniform heating
with only six independent restrictions, ignoring nonzero values on inactive
axes, and rejection of rank-deficient and empty partial masks.
On this mesh, the maximum displacement-component error against the analytic
Poisson-contraction field was 2.19e−15 m, the largest support-force component
difference was 8.09e−12 N, and the elastic-energy error against 0.027 J was
3.13e−17 J. Three Linux Release trials took 0.435–0.556 s with reaction
recovery enabled; whole-process peak RSS was up to 89,924 KiB and includes
a separate no-recovery control. These are example measurements, not a speedup.

## Streaming assembly for constrained elasticity

Elastic stiffness assembly streams into sparse row accumulators instead of
storing 144 triplets per tetrahedron. Physical loads are assembled first.
Prescribed columns are eliminated in the original element-contribution order
before remaining duplicates are combined; fixed rows retain exact identity
equations and initial values. Constant shape gradients are cached for the
load pass, stiffness pass and stress/reaction recovery. The physical model,
boundary conditions and accuracy criteria are unchanged.

Use `build/toxal_elastic_reactions_3d_reference --sliding --settlement --scale`
to exercise both partial restraints and nonzero prescribed displacement.
The witness checks the analytic displacement, nodal reactions and elastic
energy, and emits a fingerprint of displacement, strain, stress, reactions,
residuals, energy and iteration count. `--large` can be used in place of
`--scale` for the 32³ subdivision case. The fingerprint is a within-host
regression check, not a cross-compiler reproducibility promise.

On Linux (GCC 14.2, Intel Xeon Platinum 8573C, one pinned logical CPU), four
alternating baseline/candidate pairs on 16,464 tetrahedra had the same
fingerprint. The candidate also matched it under a 64 MiB virtual-address cap, where the baseline
failed. Uncapped process peak RSS decreased from 89,928 to 33,096 KiB (−63.2%).
Median full-solve time with reaction recovery was 0.480 to 0.316 s on this
fixture. The separate larger test solved 196,608 tetrahedra with 106,719 free
components, used 365,196 KiB peak process RSS, and matched the analytic field
to 7.03e−14 m in the worst displacement component. It is a single-case
verification, not a broad application benchmark.

## Stable bulk/shear constitutive decomposition

For finite isotropic material parameters admit the independent positive
binary64 moduli

    K  = E / [3 (1 - 2 nu)]
    mu = E / [2 (1 + nu)].

Do not recover K as lambda + 2*mu/3 near nu=-1, where large opposite
terms can cancel even when K is finite. Assembly uses the equivalent
volumetric/deviatoric weak form and prescribed rows are replaced by
identity without evaluating their unused stiffness entries. Stress
recovery uses

    sigma = K*tr(epsilon_el)*I + 2*mu*dev(epsilon_el),

where each diagonal deviatoric entry uses pairwise diagonal strain
differences divided by three. Equal normal strains therefore give exactly
zero deviatoric strain in floating point. The prescribed thermal eigenstress
is 3*K*alpha*deltaT, and strain energy is evaluated using the nonnegative
sum of volumetric and deviatoric constitutive work.

Independent synthetic verification on 2027-01-02 uses 600 fully prescribed
unit-tetrahedron cases, covering ordinary and near-boundary Poisson ratios,
several Young moduli, dilation, clamped and free thermal expansion,
deviatoric normal strain, and tensor shear. The exact rational reference
computes all six stresses, energy and twelve nodal reaction components.
The previous implementation falsely rejected 15 cases and had 780
nonzero outputs with relative error greater than 1e-12. The candidate
accepts all 600 cases, with no lost/spurious nonzero outputs and maximum
observed nonzero relative error 2.18e-16 over 11,400 scalar reference
outputs. Candidate -O0 and -O2 results agree byte-for-byte. Existing ordinary
free-traction, affine elasticity, scale and one-way thermoelastic tests pass.

Reproduce with a C++20 compiler and Python 3 standard library after
building the normal native TOXAL core in build:

```sh
mkdir -p /tmp/toxal-auxetic-check
g++ -std=c++20 -O2 -Iinclude src/physics/linear_elasticity_3d.cpp tests/verification/elasticity_auxetic_probe.cpp build/libtoxal_core.a -pthread -o /tmp/toxal-auxetic-check/O2
g++ -std=c++20 -O0 -Iinclude src/physics/linear_elasticity_3d.cpp tests/verification/elasticity_auxetic_probe.cpp build/libtoxal_core.a -pthread -o /tmp/toxal-auxetic-check/O0
python3 tests/verification/elasticity_auxetic_oracle.py /tmp/toxal-auxetic-check/results /tmp/toxal-auxetic-check/O2 /tmp/toxal-auxetic-check/O0
```

The script writes input data, native outputs and reference-comparison CSV.
An optional prior baseline executable may precede the two candidate
binaries.

These near-boundary checks are prescribed constitutive tests, not evidence
of reliable unconstrained or poorly restrained solves as nu approaches -1
or 0.5. The ratio K/mu or its reciprocal can become extremely small, leaving
the assembled free-displacement system ill-conditioned in binary64.
No stabilization, arbitrary mesh condition bound, large-deformation,
measured material or structural safety claim is made.
