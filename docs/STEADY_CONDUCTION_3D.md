# Steady conduction through tagged 3D solids

## Reproduce the simulation

From the repository root on a single-configuration CMake build:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure
./build/toxal_gmsh_diffusion_3d examples/gmsh_diffusion_3d/two_layer_wall.msh --material 11 2 --material 22 6 --temperature 101 400 --convection 102 12 300 --vtk wall.vtk
python verification/verify_tagged_conduction_3d.py ./build/toxal_gmsh_diffusion_3d examples/gmsh_diffusion_3d/two_layer_wall.msh
```

On a Visual Studio multi-configuration build the executable is
`build/Release/toxal_gmsh_diffusion_3d.exe`. Open `wall.vtk` as a legacy
unstructured grid. It has nodal `temperature`, cell `material_id` and cell
`heat_flux` vectors in global Cartesian coordinates. With `--heat-source`
the VTK result additionally contains `heat_generation` in W/m³ per cell,
including the uniform `--source` contribution if specified. The verifier uses the
Python standard library. CTest registers it when a Python interpreter is available.
The C++ library, CLI, unit tests and wall smoke test run independently of Python.

## Model input

| Argument | Physical meaning in SI units |
| --- | --- |
| `--material volume_id k` | Isotropic conductivity in W/(m·K). Supply each volume ID once, including 0 for untagged tetrahedra when present. |
| `--material-tensor volume_id xx yy zz xy xz yz` | Symmetric positive-definite 3D conductivity tensor in global coordinates, W/(m·K). Six independent components; use either scalar or tensor for each volume ID. |
| `--temperature face_id T` | Prescribed nodal temperature in K on that surface. |
| `--flux face_id q_out` | Outward heat flux in W/m². Positive removes heat. |
| `--convection face_id h T_inf` | Outward flux equals `h (T − T_inf)`, with `h ≥ 0` in W/(m²·K). |
| `--source Q` | Uniform volumetric heating in W/m³. Default zero. |
| `--heat-source volume_id Q` | Signed volumetric source density in W/m³ for a selected volume ID. Can repeat for different IDs; unlisted IDs add zero. This density adds to `--source`. |
| `--vtk output.vtk` | Optional file containing the solved nodal and cell fields. |
| `--flux-report` | Print per-physical-surface triangle count, area (m²), and outward conductive heat rate (W), including untagged ID 0. |
| `--jump-report` | Print a weighted interior normal-flux jump indicator and maximum face jump for the solved raw P1 field. Not a complete error estimate. |
| `--balance-report` | Independently reassemble FEM weak-form residuals and report global source, Neumann, Robin, nodal reactions and free-equation residuals in W. |
| `--quality-report` | Report total mesh volume, minimum tetrahedral mean ratio, minimum dihedral angle and worst element index before solving. |
| `--min-mean-ratio q` | Reject a mesh before assembly if its minimum mean ratio is below the user-selected threshold (0 < q ≤ 1); also enables the quality report. |
| `--check-mesh` | Import and report mesh quality without running a thermal solve. May be combined with `--min-mean-ratio q`. |

### Gmsh named physical groups

The Gmsh MSH 2.2 or 4.1 ASCII `$PhysicalNames` section can define quoted group names,
including spaces and escaped quotes. Every tagged argument (`--material`,
`--material-tensor`, `--heat-source`, `--temperature`, `--flux`,
`--convection`) accepts a numeric physical tag or its exact name.
The importer validates records, and names are scoped by geometric dimension
(3 for volumes, 2 for boundary surfaces). Untagged IDs use numeric 0.

```sh
toxal_gmsh_diffusion_3d tests/data/unit_tetrahedron.msh \
  --material solid 1 --temperature fixed-temperature 0 --heat-source solid 20
```

Use meters for mesh coordinates. Supply conforming four-node tetrahedra with shared
interface vertices. Surface triangle records identify *exterior* faces. An interior
physical triangle record is rejected. Omit interior surface records and identify
the adjoining solids by their volume IDs. Unassigned exterior faces are insulated.
The executable rejects absent, duplicate and conflicting assignments. The shorthand
`toxal_gmsh_diffusion_3d mesh.msh tag` runs the unit-conductivity, unit-source example
with zero temperature on the selected tag.

### Gmsh MSH 4.1 and mesh-quality screening

The public `read_gmsh_tetrahedra` importer accepts both MSH 2.2 ASCII and
MSH 4.1 ASCII. For MSH 4.1 it maps entity physical groups and names, handles
sparse node/element identifiers, multiple node and element blocks, and
parametric node coordinates, then reuses TOXAL's validated topology and
outward-boundary-face extraction. The steady and transient Gmsh CLIs use this
same importer, so the two study types share the same format and physical-group
semantics.

Only first-order point, line, triangle and tetrahedron records are accepted.
Binary input, high-order elements, partitioned/periodic metadata, unsupported
sections and entities assigned to multiple physical groups are rejected rather
than silently discarded. The current MSH 4.1 adapter buffers and normalizes the
input before passing it through the MSH 2.2 topology reader; very large files
may therefore require additional memory.

Inspect a mesh without assigning materials or running the solver:

```sh
./build/toxal_gmsh_diffusion_3d tests/data/unit_tetrahedron41.msh --check-mesh
```

The report includes total tetrahedral volume, minimum mean ratio (0 to 1,
with 1 representing a regular tetrahedron), minimum dihedral angle and the
zero-based index of the worst element. The minimum angle uses a scaled
`atan2` formulation. Its sine numerator is the absolute scaled tetrahedral
determinant times the scaled shared edge length, rather than the inverse
cosine of a rounded unit-normal dot product. This preserves resolvable small
positive angles on thin, nondegenerate tetrahedra that previously produced
a spurious zero report. The geometry admission tolerance and mean-ratio gate
are unchanged; this is a finite-precision diagnostic, not an exact geometric
predicate or a guarantee of FEM accuracy.

Apply a pre-solve screening threshold
with `--check-mesh --min-mean-ratio 0.8`, or combine
`--quality-report --min-mean-ratio 0.8` with a normal thermal solve. A failed
threshold stops the run before FEM assembly. The threshold is user-selected:
it is not a universal acceptance limit and does not establish discretization
accuracy, solver convergence or engineering certification.

## Discretization

For each tetrahedron, the diffusion matrix is the integral of
`grad(N_i) · K grad(N_j)`. Four positive degree-two volume points integrate
conductivity and source. Three degree-two face points integrate heat flux and
convection. Convection adds an `h N_i N_j` face matrix and an `h T_inf N_i` load.
A prescribed outward flux contributes `−q_out N_i` to the right-hand side.
Symmetric elimination lifts prescribed temperatures into the free equations.
TOXAL assembles CSR and solves with Jacobi-preconditioned CG. Tagged mode uses a
relative true-residual tolerance of 1e-12 with zero absolute tolerance. An
unanchored connected component needs balanced loads and receives a volume-mean-zero
reference temperature.

The same physical-tag table can now supply different volumetric heat-generation
densities. For example, `--heat-source 11 120 --heat-source 22 360` heats the
two layers at 120 and 360 W/m³ respectively. Negative values represent cooling.
For the C++ API, an empty `ScalarDiffusion3DProblem::source` callback means
zero spatial generation. This permits `cell_source` to be used by itself;
when a spatial callback is present, the per-cell density is additive to it and
follows exactly the tetrahedron element order. Nonfinite source densities and
incomplete per-cell source vectors are rejected.
Per-volume sources are applied at volume quadrature points, including in the
pure-Neumann compatibility test.

With the 400 K hot wall, 12 W/(m²·K) convection to 300 K and the
two conductivities 2 and 6 W/(m·K), the independent one-dimensional solution
has heat flux 144 W/m² at the hot wall, 204 W/m² at the material interface
and 384 W/m² at the cold surface; the interface temperature is 356.5 K
and the cold temperature is 332 K. The total volumetric generation is 240 W.
The Python verifier checks exported temperature/flux convergence on
successively refined meshes, rather than assuming raw P1 element flux
is pointwise exact where sources are present.

The C++ problem accepts a spatial scalar callback, a spatial symmetric
positive-definite tensor callback, or `ScalarDiffusion3DProblem::cell_diffusivity`.
The vector follows `mesh.elements` ordering. An alternative
`ScalarDiffusion3DProblem::cell_diffusivity_tensors` holds one
`SymmetricTensor3D` per tetrahedron. The two cell arrays and either spatial
material callback are mutually exclusive. Both the linear solver and flux
postprocessor validate tensor positive definiteness. For mixed CLI material
types, scalar values are promoted to diagonal tensors, preserving the physical
isotropic conductivity.

Run a mixed isotropic/anisotropic tagged wall (here off-diagonals are zero so
the one-dimensional analytical reference remains valid):

```sh
./build/toxal_gmsh_diffusion_3d examples/gmsh_diffusion_3d/two_layer_wall.msh \
  --material-tensor 11 2 9 4 0 0 0 --material 22 6 \
  --temperature 101 400 --convection 102 12 300 --vtk anisotropic-wall.vtk
```

General nonzero cross terms produce transverse heat flux under an axial
temperature gradient. Exterior insulation and the prescribed boundaries must
therefore be physically consistent; no one-dimensional solution is assumed in
that case. Assembly and flux recovery select the
same material on each tetrahedron. Continuous P1 interpolation enforces temperature
continuity across a bonded interface. The recovered flux is the cell average of
`−K grad(T_h)`. Its tangential components can jump across materials. General raw
P1 face fluxes need a separate equilibration procedure for local conservation.

## Tagged exterior boundary heat-flow diagnostic

Append `--flux-report` to the Gmsh example command to print signed outward
conductive heat rates for every surface physical ID. The report uses the *owner*
tetrahedron's cell-averaged raw P1 flux and the geometric outward face-area
vector. Face winding and tetrahedral node ordering do not affect the result.
The API `evaluate_tagged_boundary_flux_3d` also checks for duplicate faces,
incorrect vector lengths, nonfinite fluxes, and interior triangles passed
as exterior surfaces.

On the two-layer analytical wall, physical ID 101 (hot surface) has outward
rate **−240 W** and ID 102 (convection surface) has **+240 W**, each over
1 m². Untagged insulated faces have zero axial conduction; the net is zero
within numerical tolerance. Positive reported values mean heat exits the solid.

**Numerical limitation:** this diagnostic integrates the raw cell-average flux,
not the prescribed Neumann/convection load or the FEM Dirichlet reaction.
It is exact for constant conductivity and affine temperatures on each cell,
as in the analytical wall. With spatially varying conductivity, a nonzero
source, or general finite-element errors, raw P1 fluxes are not locally
equilibrated. Reported surface rates therefore are estimates and their sum
is **not** an enforced conservation identity. The volume-integrated source
and FEM reaction require a separate consistent balance computation before
the output can be used as a strict energy-conservation certificate.

## Interior normal-flux continuity diagnostic

Append `--jump-report` to a solved Gmsh case, or call
`evaluate_interior_flux_jumps_3d` from
`toxal/fem/interior_flux_jumps_3d.hpp`, to inspect every shared tetrahedral
face. For an interior face `F`, let `q_1` and `q_2` be the adjacent
cell-averaged raw P1 conductive fluxes, and let `n_1` and `n_2` be their
outward unit normals. The signed jump is

`J_F = q_1 · n_1 + q_2 · n_2`.

With `h_F` equal to the longest edge of the triangular face, the global
continuity indicator is

`eta_jump = sqrt(sum_F h_F |F| J_F^2)`.

Half of each nonnegative face contribution is assigned to each adjacent
tetrahedron; the API returns those per-cell indicators, the face owners,
geometry and signed jump. Every shared face is counted once. Boundary faces
are excluded.

**Scope:** this measures continuity of the element-averaged raw P1 flux only.
It does not include cell-source residuals, exterior-boundary mismatch or
sub-element conductivity variation. It is not a guaranteed PDE error bound,
a locally conservative flux reconstruction, or an engineering-validation
result. A zero indicator does not establish that the temperature solution is
accurate. The diagnostic does not modify the mesh or solver.

## Discrete global energy balance

Append `--balance-report` to the Gmsh CLI to evaluate the *assembled weak
form*, using the same volume and boundary quadrature as the steady FEM solver.
This is separate from the `--flux-report` option, which integrates raw,
non-equilibrated P1 cell fluxes across exterior faces.

With positive heat **leaving** the mesh, the accounting is:

`total_generated = Neumann_out + Robin_out + constraint_out + signed_defect`

- `total_generated` integrates the spatial `--source` plus all
  per-volume `--heat-source` contributions (negative for cooling).
- `Neumann_out` integrates prescribed outward boundary flux.
- `Robin_out` integrates `h (T_h - T_ambient)` at the same face samples.
- `constraint_out` is minus the sum of **unconstrained-system weak residuals
  evaluated at constrained nodes**. It includes reactions at face-prescribed
  and explicitly pinned vertices. It is not a per-Dirichlet-face traction map.
- `signed_defect` is what remains after the above flows are accounted for.
  The maximum absolute weak residual on free nodes is also printed; this
  provides an additional numerical check even when the signed sum cancels.

For the zero-source two-layer reference, FEM Robin outflow is 240 W and the
Dirichlet reaction is −240 W, with a near-zero defect. For the regional source
case, the FEM integral produces 240 W of generation; its Neumann + Robin +
constraint rates add to the same value within the numerical acceptance
tolerance. The pure-Neumann zero-mean gauge is not counted as a physical
boundary reaction.

**Scope and limitations:** these quantities certify *discrete global
equilibrium* of the particular Galerkin system and supplied field to the
reported tolerances. They do not certify pointwise heat-flux continuity,
local element conservation, continuum discretization accuracy or
experimental agreement. An intentionally unconverged field may still have
a small global signed defect, which is why the free-equation residual is
reported. Reassembling the residual requires an extra pass over the mesh
only when the option is requested.

## Analytical verification

The six-tag anisotropic regression also imposes the manufactured affine field
`T(x) = 400 - 24x` K on the unit cube. The constant symmetric tensor has
diagonal `(2, 9, 4)` and off-diagonal `(Kxy, Kxz, Kyz) = (1, -0.5, 0.25)`
W/(m·K), so its analytical flux is `(48, 24, -12)` W/m². Both x faces
prescribe temperature and the four remaining tags prescribe the signed
outward flux. On 48, 384 and 3,072 tetrahedra the verification checks nodal
temperature, all exported cell flux components, face counts and areas,
all six signed integrated powers and the signed energy balance. An
independent negative control omits both y-face fluxes: their sum is zero,
so a small global balance defect does not excuse the resulting large
temperature error. This is an affine reproduction test, not a measured
convergence rate or experimental calibration.


The supplied 1 m wall has unit cross section and two 0.5 m layers. The hot surface
is 400 K. The cold surface exchanges heat with 300 K ambient at 12 W/(m²·K).
The series resistance per unit area is `0.5/2 + 0.5/6 + 1/12`. This gives an
axial flux of 240 W/m², an interface temperature of 340 K and an outer surface
temperature of 320 K. Swapping the conductivities moves the interface to 380 K.
Reference: [COMSOL Heat Transfer Module User’s Guide, thermal resistances in series](https://doc.comsol.com/6.3/doc/com.comsol.help.heat/HeatTransferModuleUsersGuide.pdf).

The following GCC 14.2 Release results were read from the 12-tetrahedron VTK file.
Temperature and flux gates allow margin above the 1e-12 linear stopping tolerance
for gradient recovery and cross-platform floating-point differences. For a zero
reference, the absolute residual is the acceptance metric.

| Quantity | Reference | Computed | Absolute error | Relative error | Absolute limit |
| --- | ---: | ---: | ---: | ---: | ---: |
| Worst interface temperature, K | 340 | 340.00000000000011 | 1.14e-13 | 3.34e-16 | 2e-8 |
| Worst cold-surface temperature, K | 320 | 320.00000000000011 | 1.14e-13 | 3.55e-16 | 2e-8 |
| Worst axial heat flux, W/m² | 240 | 239.99999999999864 | 1.36e-12 | 5.68e-15 | 2e-7 |
| Hot-face outward rate, W | −240 | −240.00000000000023 | 2.27e-13 | 9.47e-16 | 2e-7 |
| Cold-face outward rate, W | 240 | 240.00000000000068 | 6.82e-13 | 2.84e-15 | 2e-7 |
| Net outward heat rate, W | 0 | 4.55e-13 | 4.55e-13 | — | 2e-7 |

A second run sets a uniform source of 120 W/m³ and outward flux of 240 W/m² at
the right boundary. The analytical flux is `q_x(x) = 120 + 120 x`. The temperature
starts at 400 K with slope `−q_x/k` in each layer. An independent positive
Duffy-transformed tensor Gauss rule integrates the squared temperature error
(degree four) and the squared vector flux error over every exported tetrahedron.

| Tetrahedra | Temperature L2 error | Order | Flux L2 error | Order |
| ---: | ---: | ---: | ---: | ---: |
| 48 | 1.007988826 | — | 16.86907852 | — |
| 384 | 0.259021484 | 1.9603 | 8.560864074 | 0.9786 |
| 3,072 | 0.065282435 | 1.9883 | 4.312253592 | 0.9893 |

The unit-volume domain makes the L2 errors numerically equal to RMS errors in K
and W/m². Acceptance requires orders of at least 1.7 and 0.85 on both refinements
and fine-grid errors below 0.08 K and 5 W/m². Both the analytical and the
refinement tables passed. The end-to-end verifier also checks a mixed tensor/scalar tagged wall against
the same analytical temperature, axial flux, transverse flux and heat-rate
targets, and confirms invalid material tensors cannot replace a prior VTK
result. Separate C++ regressions exercise per-cell non-diagonal tensor
stiffness with winding reversal, two anisotropic layers with exact affine
solutions, continuous normal flux and discontinuous transverse flux, and
rejection of non-SPD or ambiguous material data.

Separate C++ regressions exercise an oblique interface
with conserved normal flux and discontinuous tangential flux, symmetry and the
constant mode of each element matrix, reversed element orientation, bad material
data and incompatible pure-Neumann loads. The CLI verifier also checks that failed
runs preserve an existing result.

## Performance measurements

Append `--benchmark` to the Python command above for a three-run median of the
complete imported-mesh solve and VTK export at each size. Numbers below use GCC
14.2 Release on an x86-64 Linux AMD EPYC 9V74 host. Wall times below are medians
of five measured runs per size. Peak resident memory comes from per-process
`wait4`. CG times are medians of three separate instrumented runs. File I/O is
included in wall time. The solver runs serially.

| Tetrahedra | DOFs | Constrained CSR nonzeros | CG iterations | CG time, ms | End to end, s | Peak RSS, MiB |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3,072 | 729 | 4,295 | 67 | 0.56 | 0.0204 | 4.27 |
| 24,576 | 4,913 | 31,503 | 128 | 5.12 | 0.1319 | 20.34 |
| 82,944 | 15,625 | 103,127 | 183 | 22.91 | 0.5300 | 63.71 |

On the largest mesh the FEM solve, including geometry checks, assembly, CSR
construction and CG, took a median 0.213 s. CSR construction took 0.026 s.
The constrained triplet buffer had 1,319,665 entries before CSR coalescence.
Profiling identified five complete mesh topology traversals. The importer now
obtains validation and exterior faces in the same traversal, reducing the full
workflow to four. In alternating before/after measurements, the largest case moved
from 0.5655 s to 0.5300 s. The smallest case varied from 0.0179 s to 0.0204 s.
These timings characterize this mesh family and host.

Each P1 element contributes 16 stiffness triplets. CSR matrix-vector work scales
with the stored nonzeros per iteration. The current triplet buffer, ordered maps
and geometry validation account for memory beyond the final CSR arrays. Element
integration is a candidate for parallel execution if deterministic shared-node
assembly is addressed. The present verification covers steady bonded conduction,
conforming linear tetrahedra and the stated mesh sizes. Thermal contact resistance,
experimental validation and industrial-scale performance remain open.
