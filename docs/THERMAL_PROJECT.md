# Native thermal project, schemas 1 and 2

The installed C++20 `toxal-run` process reads a self-contained SI model. It builds the mesh, assigns the material and boundary conditions, solves stationary heat conduction, and returns temperatures and heat rates. The model and codec are also available to SDK clients in `toxal/model/thermal_project.hpp` and `toxal/io/thermal_project.hpp`.

## Run the reference wall

~~~sh
toxal-run check convecting_wall.toxal
toxal-run show convecting_wall.toxal
toxal-run save-as convecting_wall.toxal saved.toxal
toxal-run solve saved.toxal --vtk wall.vtk
~~~

The `show` operation emits the canonical versioned model to standard output. [Desktop authoring and field probes](THERMAL_DESKTOP.md) · [Numerical verification report](verification/thermal-project-v1.md).

The SDK installs the runner in `bin` and the project examples, including `anisotropic_wall.toxal`, in `share/toxal/projects` under the default install layout. A CMake consumer can use `TOXAL::Runner` and `TOXAL_PROJECT_EXAMPLE_DIR`. Open the VTK unstructured grid in ParaView to inspect point temperature in K and cell heat flux in W/m². Material tag 1 designates the single homogeneous solid.

## Model contract

Use printable ASCII, spaces or tabs between fields, and LF or CRLF line endings. Blank lines and comments beginning with `#` are accepted. Each non-comment line has the indicated fields in order. Example input:

~~~text
TOXAL_PROJECT 1
project convecting-wall
geometry wall box 0.5 0.5 0.5
mesh tets wall structured_tet 8 3 2
material homogeneous isotropic 2
study steady steady_heat tets homogeneous
source steady 0
solver steady cg jacobi 2000 1e-13 1e-14
boundary steady wall xmin temperature 400
boundary steady wall xmax convection 12 300
end
~~~

The distributed `examples/projects/anisotropic_wall.toxal` uses a synthetic material for an exact field test. A schema-2 anisotropic project uses the same model records with the tensor material form:

~~~text
TOXAL_PROJECT 2
project anisotropic-wall
geometry wall box 0.5 0.25 0.125
mesh tets wall structured_tet 6 2 1
material benchmark-solid anisotropic 2 3 4 0.25 -0.15 0.10
study steady steady_heat tets benchmark-solid
source steady 0
solver steady cg jacobi 2000 1e-13 1e-14
boundary steady wall xmin temperature 400
boundary steady wall xmax convection 12 300
boundary steady wall ymin outward_flux -37.5
boundary steady wall ymax outward_flux 37.5
boundary steady wall zmin outward_flux 22.5
boundary steady wall zmax outward_flux -22.5
end
~~~

| Record | Meaning and units |
| --- | --- |
| project | Unique persistent project ID |
| geometry | Geometry ID, box, three positive axis lengths in m, with the minimum corner at the origin |
| mesh | Mesh ID, geometry ID, structured tetrahedra, three positive subdivision counts |
| material | Material ID and either positive isotropic conductivity or a symmetric positive-definite tensor in W/(m·K) |
| study | Study ID, stationary heat conduction, mesh ID and material ID |
| source | Study ID and spatially uniform signed volumetric generation in W/m³ |
| solver | Study ID, CG, preconditioner (`none`, `jacobi`, `ic0`), iteration budget, relative and absolute residual tolerances |
| boundary | Study ID, geometry ID, one of `xmin xmax ymin ymax zmin zmax`, then `temperature T` (K), `outward_flux g` (W/m²) or `convection h T_ambient` (W/(m²·K), K) |
| end | Required final record |

Schema 1 retains the original isotropic material record and is still written for isotropic projects. Schema 2 adds `material ID anisotropic Kxx Kyy Kzz Kxy Kxz Kyz`, where the six finite entries define a symmetric conductivity tensor in the global Cartesian frame, in W/(m·K). The tensor must be numerically positive definite under the same scaled Cholesky check used by FEM assembly. Its full tensor is used for both the weak form and Fourier heat flux; off-diagonal terms are not discarded. Schema 2 also accepts isotropic material records. The box, mesh, study, material and project use distinct identifiers of up to 64 ASCII characters, beginning with a letter and continuing with letters, digits, underscores or hyphens. Boundary records can appear in any order after the solver. Each side accepts one assignment. Unassigned sides are insulated. At least one fixed temperature or positive convection coefficient anchors absolute temperature. Intersecting fixed sides must agree. Changing the dimensions or the mesh density preserves side selections. Parameters are model inputs, and the example uses constructed verification values.

`check` parses the record, validates physical inputs and references, and constructs and validates the mesh. `save-as` writes canonical ASCII with round-trip double precision, reopens the staged record and replaces the destination after successful read-back. The format rejects unknown versions, missing or extra fields, trailing data, invalid references, and nonfinite numbers. Project streams are limited to 64 KiB, generated meshes to 196,608 tetrahedra and CG to 100,000 iterations. These are file-runner resource limits. The underlying numerical SDK has its own interfaces. Relative tolerance must be in [0, 1), absolute tolerance nonnegative, and at least one must be positive.

A successful solve emits a `TOXAL_RESULT 1` header followed by named scalar fields, and optionally a VTK result. Positive heat rates are outward. `residual` is the CG residual of the constrained linear system. `max_free_residual_W` and `balance_defect_W` come from reassembly of the thermal weak form. Failed solves return a nonzero process status and leave any previous VTK result intact. Project and VTK writes use a same-filesystem staging directory. Recovery from whole-machine power loss or an untrusted shared output directory is outside this contract.

The 3D heat ledger evaluates conduction relative to each tetrahedron's
reference temperature and computes film power from interpolated nodal
differences to ambient. This avoids interpreting roundoff in absolute
temperature or two large cancelling film terms as net heat. It does not
alter the temperature solve or the Krylov residual. The native
`toxal_thermal_project_offset_heat_ledger` regression tests equilibrium,
both signs of a one-ULP film temperature difference, and a nonuniform
linear wall against the independent planar-film integral.

## Compare isotropic conductivity values

Run the same stationary box with up to 32 distinct positive conductivity
values in W/(m·K), listed in the order you want to compare:

~~~sh
toxal-run sweep-conductivity examples/projects/convecting_wall.toxal 0.5 2 8 > material-study.csv
~~~

Only conductivity changes; geometry, mesh divisions, thermal loads and solver
settings stay fixed. The native runner prints a CSV of the requested
conductivity, temperature extrema, signed heat rates, energy defect, maximum
physical free residual and CG iteration counts. No VTK or project copies
are written. Tensor projects are refused rather than silently made isotropic.
If any case is invalid or fails to solve, the command returns a nonzero status
with a diagnostic on standard error and no CSV rows. When redirecting stdout,
choose a new output filename; the shell opens the target before the solver runs.

The independent test verifies temperatures and power against the resistance
formula for the convection wall and against separate native solves. It also
checks deterministic ordering and late-failure handling. The tool is a
one-parameter sensitivity sweep, not a material database or an optimization
algorithm, and it does not model temperature-dependent conductivity.

## Compare convection coefficients on one face

Use a stationary box with an existing convection boundary on the selected
side. Pass 1–32 distinct positive coefficients in W/(m²·K):

~~~sh
toxal-run sweep-film examples/projects/convecting_wall.toxal xmax 3 12 48 > film-study.csv
~~~

The selected side's coefficient is the only input that changes. Its
ambient temperature, other faces, material (isotropic or anisotropic),
mesh and solver controls retain their original values. Use `xmin`, `xmax`,
`ymin`, `ymax`, `zmin` or `zmax`. A side that is fixed-temperature,
prescribed-flux or unassigned cannot be swept.

Each row contains the coefficient, temperature extrema and the same signed
heat balance and solver diagnostics as the conductivity sweep.
`convection_out_W` is the **net over all convective faces**; opposing films
can cancel even when substantial heat passes through the part. The command
does not report the selected face's individual power, infer a film
coefficient, or simulate airflow. It keeps your requested row order,
does not change the project or write a VTK, and emits no CSV when any
case is invalid or the native solve reports failure. Choose a new file
when redirecting output: the shell creates or truncates that file before
the runner can validate the inputs. Inspect solver diagnostics and
temperature differences relative to your engineering tolerance.

The tests compare against an analytical slab resistance network and
independently invoked solves, including opposite-side sweeps on a
diagonal anisotropic material.

## Compare uniform heating and cooling loads

For a stationary box, pass 1–32 distinct source densities in W/m³:

~~~sh
toxal-run sweep-source examples/projects/convecting_wall.toxal -640 0 640 > load-study.csv
~~~

Positive values add heat, negative values remove heat, and zero is the
unloaded control. The command changes only the uniform volumetric source,
keeping the geometry, mesh, material, boundaries and solver options fixed.
It reports the input density as `source_W_m3`, the resulting temperature
extrema, signed total generation and boundary power in watts, and native CG
diagnostics. It preserves input row order, writes no VTK, and leaves the
project unchanged. A failed case produces no CSV on stdout, even if earlier
cases solved; choose a new output file because shell redirection can truncate
a file before validation.

The independent source-sweep test compares a cooled, unloaded and heated
slab with equal fixed end temperatures against the quadratic 1D solution.
It also compares each row with a separate native solve and verifies that
mesh refinement reduces the error between nodes (sampled at cell
centroids), even when the nodal values are already exact to roundoff. This uniform-load
study does not model local heat sources or temperature-dependent properties.

## Formulation and verification

The runner uses TOXAL's existing P1 tetrahedral diffusion assembly for `−div(K grad T) = Q` and Fourier heat flux `q = −K grad T`. Schema 1 uses `K = kI`; schema 2 can use a homogeneous symmetric positive-definite anisotropic tensor. Exterior Neumann data prescribe `q·n = g`; convection prescribes `q·n = h(T−T∞)`. The balance is generated power minus prescribed, convective and fixed-temperature outward power. The adapter calls the FEM routines for flux recovery and reaction accounting.

The desktop independently integrates signed film power over the accepted P1
boundary field before displaying a box result. Opposite inward and outward
contributions must be allowed to cancel. The audit stores its quadrature terms
as packed doubles and checks cancellation during the face scan; cancelling
validation leaves the previous accepted result in place. This audit does not
change the native solver, heat budget, or project format.


For the supplied wall, `q_x = (T_hot−T∞)/(L/k + 1/h)`, giving 300 W/m², 75 W through the 0.25 m² cross section, and a 325 K cold surface. The independent verifier reads every exported nodal temperature and cell flux. For the heated wall it uses `T(x) = T_hot + ((QL−g)x − Qx²/2)/k` and `q_x(x) = g − Q(L−x)`. It evaluates cell-centroid temperature and vector-flux RMS errors on four uniform refinements. These sampled norms use equal-volume tetrahedra. The test checks boundary reactions and power separately. [Plane-wall heat equation derivation, Ankara University](https://acikders.ankara.edu.tr/pluginfile.php/206354/mod_resource/content/0/ENE%20305335-Chapter%203%20continues-1.pdf).

~~~sh
ctest --test-dir build -R 'toxal_thermal_project|toxal_unit_tests' --output-on-failure
python verification/verify_thermal_project.py generated build/toxal-run examples/projects/convecting_wall.toxal
python verification/benchmark_thermal_project.py build/toxal-run examples/projects/convecting_wall.toxal 8 16 32
~~~

The benchmark records end-to-end solve time without VTK export, process peak RSS (Linux KiB), CG iterations and true residual, cold-surface and power error, and energy defect. Each row starts a new process. The benchmark validates every requested grid using the installed runner before timing and emits its CSV only after all requested rows pass. For this cubic grid, `32³` reaches the file-runner limit of 196,608 tetrahedra; `33³` is rejected before timing. This is not the underlying SDK mesh limit. Supported geometry is a single axis-aligned box with one homogeneous material. Schema 1 is isotropic; schema 2 adds one constant anisotropic tensor. Transient studies, external meshes, spatially varying materials, electric coupling and material catalogues are not yet part of the native project format. The Qt desktop editor can author, save, reopen and solve both schema-1 isotropic and schema-2 constant-anisotropic projects. Legacy SDK APIs and checkpoint formats keep their own version contracts.

The [internally heated cube verification](verification/heated-cube.md) checks genuinely three-dimensional conduction against a bounded continuum series, a nodal SciPy implementation check and an independent cell-centred finite-volume calculation. Open `internally_heated_cube.toxal` from the installed projects directory to reproduce the study.


### Cross-load thermal reciprocity

At fixed conductivity and film coefficients, the linear steady weak form
has a symmetric operator after eliminating prescribed-temperature nodes.
With a common 300 K reference subtracted, the same load shapes that add
heat also measure its response: volume average for uniform generation,
area average for the prescribed-flux face, and area average weighted by
the corresponding film for an ambient perturbation. Each fixture is
normalized to a one-watt right-hand-side load; measured responses are in
K/W. For two loads i and j, applying i and reading response j equals
applying j and reading response i. This is a discrete consistency test,
not an analytical temperature benchmark or a test of mesh accuracy.

The verifier integrates the exported P1 nodal values using tetrahedron
volumes and actual exterior triangle areas. It exercises both material
schemas, two grids and three preconditioners. A reversed prescribed-flux
load still balances globally when solved with that input, but fails the
reciprocity check when evaluated against the declared inward load.
The check cannot detect every symmetric assembly or modeling error.

~~~sh
python verification/verify_box_reciprocity.py build/toxal-run
ctest --test-dir build -R toxal_thermal_project_reciprocity --output-on-failure
~~~

### Temperature envelope under directional conduction

A source-free box with a 400 K fixed face, a film at ambient 300 K,
and all other faces insulated has a continuum temperature bound of
300–400 K. In the weak equation, testing with `max(T−400 K, 0)`
or the signed deficit `min(T−300 K, 0)` gives nonnegative conduction
and film terms; their sum is zero. The same truncated function is not
generally a discrete P1 test function. Linear finite elements can
therefore exhibit excursions on meshes that do not satisfy a discrete
maximum-principle condition. For background on mesh conditions in
anisotropic diffusion, see [Li and Huang](https://arxiv.org/abs/1003.4530).

This fixture measures the excursions rather than clamping them. It fixes
geometry, film and CG tolerances, varies the cross-conductivity, and refines
all three mesh axes. An isotropic control independently matches the analytic
wall. On the anisotropic case with in-plane principal conductivity ratio
1999:1, the coarse 192-tetrahedron mesh reached 284.99 K even though its
global heat balance defect was about 1.2e-13 W. At 41,472 tetrahedra no
node was outside the range by more than the 2e-8 K counting threshold.
The benchmark allows better results on a future solver; it does not require
the coarse excursions to persist.

A tight CG residual and global energy balance alone do not establish
physical bounds or mesh accuracy. Where extrema matter, check mesh
sensitivity and an independent reference. Being within the envelope does
not itself validate temperatures or fluxes. This test does not establish
monotonicity of the solver for other meshes, tensors, sources or boundaries.

~~~sh
python verification/verify_box_temperature_envelope.py build/toxal-run
ctest --test-dir build -R toxal_thermal_project_temperature_envelope --output-on-failure
~~~

### Thermal potential stationarity

A separate check approximates neither a continuous temperature profile nor a
new thermal solver. For an exported P1 box field, subtract a reference equal
to the sole fixed-face temperature so admissible trial changes vanish there.
Evaluate the discrete potential in W·K,
`J(θ) = (∫ ∇θ·K∇θ + ∫film hθ²)/2 − ℓ(θ)`, where `ℓ` uses the prescribed
volumetric source, signed outward flux, and shifted film ambient data. The
verifier recomputes cell gradients from the actual coordinates, discovers the
boundary triangles by face incidence, and integrates the square of the linear
film trace exactly (not with vertex lumping).

At a stationary solution, opposite perturbations of equal magnitude both
increase the potential by half their directional stiffness. The check uses
one interior-node direction and one broad direction reaching the Robin
faces. Two grids, both material schemas, and both signs of the mixed loads
provide eight native solves. The interior negative control changes one
temperature by 1 K without changing any boundary-adjacent cell, so the
global signed heat balance cannot see it. The second negative control lumps
the quadratic film term, which preserves the integral of a linear
temperature trace but breaks the tested stationarity condition. This is a
verification of selected directions in the discrete model, not a general
proof of accuracy or a bound on continuum errors.

~~~sh
python verification/verify_box_variational_stationarity.py build/toxal-run
ctest --test-dir build -R toxal_thermal_project_variational_stationarity --output-on-failure
~~~

### From film-limited to conduction-limited heat transfer

An isotropic slab with insulated lateral sides and opposing convective films
has an exact affine temperature field. Its through-flux is

`q = (T_hot - T_cold) / (1/h_hot + L/k + 1/h_cold)`.

The benchmark varies `Bi_hot = h_hot * L / k` from 0.0001 to 10000
(`h_cold = 3*h_hot`) with fixed geometry, conductivity and ambient
temperatures. Two grids and two CG preconditioners give 20 native cases.
The checker compares all nodal temperatures, all exported cell flux
vectors, and each signed convective power from the actual cap
triangulation against this resistance-network result. An affine exact
field is represented by linear tetrahedra, so this is not a
mesh-convergence study.

Check through-power separately from net balance. With no internal source,
the heat entering and leaving should cancel, even though both have a
nonzero magnitude. In the weakest-film fixture, a deliberately loose
absolute CG tolerance of 1 returns a zero-iteration result with zero
conductive flux. Its net heat defect is below a 1 mW screening threshold,
but it misses the analytical through-flux by 100%. This is a negative
control, not an automatic rejection rule for every project; scale
acceptance to the expected engineering signal and inspect the residual as
well as the temperature field. Conversely, tightening the requested
tolerance below numerical resolution can cause nonconvergence.

~~~sh
python verification/verify_box_film_regimes.py build/toxal-run
ctest --test-dir build -R toxal_thermal_project_film_regimes --output-on-failure
~~~

### Irregular-mesh signed-source composite wall

The separate Gmsh solver example supports tagged materials, signed regional
sources and films on the two ends. This benchmark does **not** add those
features to the native `.toxal` format or the desktop's imported-mesh editor.

```sh
cmake --build build --target toxal_gmsh_diffusion_3d
python verification/verify_irregular_composite_wall.py build/toxal_gmsh_diffusion_3d --out results/irregular-wall
ctest --test-dir build -R toxal_irregular_composite_wall --output-on-failure
```

The manufactured 1 × 0.7 × 0.45 m box has two equal-thickness materials
(2 and 8 W/(m·K)), signed source densities +180 and −90 W/m³, and
two unequal ambient films; the long sides are insulated. Each layer's
reference integrates `dq/dx = Q` and `dT/dx = −q/k`, imposes continuity
of flux and temperature at the interface, and uses outward film flux
`h(T−T_ambient)` at each end. An identical count of regular and deterministically
perturbed tetrahedra preserves both cap planes and the material interface.
Temperature and vector-flux L2 errors use per-tet Jacobians, not equal volumes.
Cap powers are reconstructed from VTK nodal temperatures and actual triangular
areas, separately from the solver's aggregate balance.

At the 6,144-cell level, the irregular mesh had a 2.18 ratio of maximum to
minimum cell volume. Its temperature L2 error was 0.0254 K versus 0.0240 K
regular, and flux L2 error was 2.60 versus 2.55 W/m². Expected outward
film powers were 7.03069 and 7.14431 W. The two powers agreed independently
with the oracle within 6e−12 W in this Linux Release run; that precision is
not a general guarantee about arbitrary shapes, meshes or boundary data.
The deliberately swapped source tags kept total generation at 14.175 W and
global imbalance below 1e−11 W, but shifted left film power from
+7.03069 W to −7.19471 W and raised the intended-field temperature L2 error
to 4.09 K. This negative control is not a solver failure: it is a demonstration
that energy conservation alone cannot catch an incorrect region assignment.

### Verification of all six tensor entries

The `anisotropic` verification suite solves the distributed x-directed wall
and generates two additional projects from the same material and mesh.
The exact temperatures are 400 − 150x, 400 − 150y and 400 − 150z K, with
coordinates in metres. Each selects a different column of the fixed tensor.
The prescribed lateral fluxes and convective ambient enforce the same affine
field throughout the box.

| Temperature gradient direction | Exact heat flux (W/m²) | Convective removal (W) |
| --- | --- | ---: |
| x | (300, 37.5, −22.5) | 9.375 |
| y | (37.5, 450, 15) | 28.125 |
| z | (−22.5, 15, 600) | 75 |

For each solve the checker evaluates all 42 nodal temperatures, all 72 cell
fluxes, the opposing thermal reactions and net energy balance. The absolute
thresholds are 2e-8 K for temperatures, 2e-8 W/m² for vector flux error, and
2e-8 W for integrated powers. These manufactured cases exercise serialization,
assembly and postprocessing for a homogeneous tensor on a box.

### Independent two-film tensor reference

Run the installed CLI against the independent analytical resistance oracle:

```sh
python verification/verify_thermal_project.py two-film /path/to/toxal-run examples/projects/anisotropic_wall.toxal
```

The test anchors the model with unequal Robin films (7 and 19 W/(m²·K)),
without prescribed temperatures. Each of three affine temperature profiles
selects a different column of the same conductivity tensor. Prescribed lateral
fluxes retain the off-diagonal components. The test checks every node, the
complete exported cell flux vectors, and the separately reconstructed
inward/outward film powers. A zero signed net power alone is not sufficient.
At the baseline Linux Release run over 48 and 384 tetrahedra per axis, the
largest errors were `8.24e-12 K` and `5.47e-10 W/m²`, respectively. This is a
steady, constant-coefficient solution check, not a transient or endurance test.

The negative control replaces prescribed lateral fluxes with insulation, leaving
the two films, tensor, and 384-tetrahedron mesh unchanged. On Linux Release the
three controls still balanced globally within `6.15e-12 W` but changed nodal
temperature by up to `3.31 K` and cell heat-flux vectors by up to
`42.49 W/m²` compared with the prescribed-load reference. The check verifies
both the global balance and a detectable field mismatch, so energy closure
alone cannot make this incorrect-load case pass the reference validation.

### Legacy VTK connectivity export

VTK connectivity rows use canonical unsigned decimal formatting and a small
bounded row buffer. Floating-point formatting and atomic file replacement are
unchanged. A 32³ wall project (196,608 tetrahedra, 35,937 vertices) produced
a byte-identical 20,477,706-byte VTK and identical solver summary to baseline
`34be71591d886037fe7e2712081e06fae6e5cabb`. In two Linux Release batches on
one AMD EPYC 9V74 worker, each with six fresh processes per binary and
baseline/candidate/candidate/baseline ordering, median solve-plus-export wall
time was 1.078 to 1.038 s and 1.061 to 1.014 s respectively. Peak RSS remained
approximately 119 MiB. This is an end-to-end local measurement, not a
cross-platform speed guarantee or a faster numerical solver.

To repeat, build `toxal-run` in Release mode on both revisions. Copy the
distributed `convecting_wall.toxal` fixture, change its `structured_tet 8 3 2`
to `structured_tet 32 32 32`, and run
`toxal-run solve wall.toxal --vtk wall.vtk` with each binary on the same volume.
Capture each summary separately and compare both files byte-for-byte.

The desktop annulus regression also integrates the exported cell flux over
each planar cap independently. With `k=2 W/(m K)` and a `100 K` drop over
`1 m`, the reference axial flux density is `200 W/m²`. Each signed cap
power is checked against that density times its triangulated cap area,
rather than against the ideal circular area alone. The raw cell-flux
integrals are not a conservative FEM reaction ledger. The existing solver
energy balance is checked separately, and a negative control with the same
temperatures and balance scalar but 10% lower exported axial flux fails both
cap power checks. This is geometry-specific verification, not a measured
COMSOL or Ansys comparison.

### Full-size dual-film tensor check

Run the opt-in benchmark through an installed runner:

```sh
python verification/verify_thermal_project.py two-film build/toxal-run \
    examples/projects/anisotropic_wall.toxal --large-two-film
```

This checks three directions at 3,072, 24,576 and 196,608 tetrahedra,
with a negative control at the largest size for each direction. Film powers
are computed by integrating the P1 temperature on each actual end triangle
rather than averaging the boundary vertices. The independent quadrature
control includes a nonuniform corner value for which the two methods differ.

Under the stock 2000-iteration cap and relative tolerance `1e-13`, both
Jacobi and IC(0) hit the cap for the largest x-axis case on Linux. The
**opt-in** suite uses IC(0) and explicit relative tolerance `1e-11`;
the native defaults and the independent temperature, flux, film power and
energy gates are unchanged. At the largest size, the observed maximum
temperature and flux errors across the three directions were
`1.486e-9 K` and `8.073e-8 W/m²`. With missing lateral loads, field errors
reached `3.409 K` and `57.1 W/m²` even though the global imbalance stayed
below `5.31e-10 W`. This tests stationary constant-tensor accuracy at the
file-runner limit, not a transient endurance run or a change to solver capacity.

When conjugate gradient cannot finish, the project runner now reports the
iteration count, initial residual norm, last reported residual norm and
requested target on stderr. At the iteration cap the reported norm is
recomputed from the system, not merely estimated from the CG recurrence.
It still returns failure, prints no success summary and leaves any existing
VTK untouched. No convergence criteria changed.

The [signed sink and coefficient-scale regression](verification/signed-sink-scaling.md) checks inward Robin heat flow, independent cap powers, and temperature/flux accuracy under common scaling.

For a two-dimensional independent comparison, see [the internally heated anisotropic plate](verification/heated-plate-two-axis.md).

For an offline comparison of raw face gradients and conservative nodal reactions, see [the fixed-face reaction audit](verification/fixed-face-reaction-audit.md).

### Mixed-face weak reaction audit

This offline extension to the rectangular P1 fixed-face audit subtracts the
known natural outward boundary integrals from each node before fixed-face
allocation. For constant specified outward flux g the triangle contribution
at each node is A*g/3. A convection face has P1 values r_i=h*(T_i-T_ambient).
The exact contribution to node i is A*(r_0+r_1+r_2+r_i)/12; the identical
formula applies at nodes incident to a neighboring fixed-temperature face.
Discarding these edge contributions or equally lumping a varying film load
does not reproduce the weak balance. Unlisted planes are insulated.

The verifier runs a manufactured anisotropic stationary wall on three
structured meshes, reverses the field and all flux signs, and compares the
temperature, full Fourier flux, five natural-face rates, fixed-face reaction
and per-node balance to the known solution. Its lateral Neumann faces cancel
in the overall power sum, but ignoring them still leaves a local imbalance.
A separate nonconstant triangle check detects lumping. This verifies the
offline postprocessor only; it adds no solver options, general mesh support
or uniquely defined shared-corner reaction. It is not hardware validation.

Run `ctest --test-dir build -R 'toxal_thermal_project_mixed_face_reactions'`
or `python3 verification/verify_mixed_face_reactions.py build/toxal-run`.

### Heated box with nonuniform convection

Two fixed y faces and two convective x faces all refer to 300 K; the z faces
are insulated and the uniform source is 920 W/m³. The wall-to-ambient
difference varies along each film even though the film coefficient is constant.
The independent oracle expands the uniform source in odd sine modes
sin(p*y), p=m*pi/B. For each mode, alpha=p*sqrt(ky/kx), U0=4*Q/(m*pi*ky*p²),
and U(x)=U0*[1-h*cosh(alpha*(x-A/2))/(kx*alpha*sinh(alpha*A/2)
+h*cosh(alpha*A/2))]. Integrate h*U(0) mode by mode with weight 2*C/p for
the power on each convective face. Refine the field and surface errors
separately. A deliberately equally distributed triangle load preserves the
same film watts but fails at free nodes; global conservation alone is not
a sufficient audit. Works on this rectangular stationary P1 setup only.

Run `ctest --test-dir build -R toxal_thermal_project_nonuniform_robin`
or `python3 verification/verify_nonuniform_robin.py build/toxal-run --output results`.

### Export a temperature-slice figure

After a result is accepted, choose **File → Export temperature slice PNG**.
The 1200 × 800 report image shows the selected plane and its physical
coordinate, in-plane extents in metres, and the full-field temperature
scale in kelvin. It uses the plotted solved nodes without inventing
intermediate values. The default retains the physical aspect ratio;
if **Fill plot (not to scale)** is enabled, the figure labels that choice.
An extremely thin true-scale slice may require Fill plot for a readable
export. Use the CSV export if you need the exact node values rather than
their colors. A model, slice or plot-scale change during the save dialog
requires starting the export again.

### Export a solved box heat flux table

Choose **File → Export box heat flux CSV** after the stationary box solve
has been accepted. Each row is a tetrahedron in the original VTK cell
order: zero-based cell ID, centroid in metres and signed Cartesian flux
components in W/m². It is a cell field, not a nodal average or the integrated
heat flow across a boundary. A model edit disables exporting the old result.
Before accepting a box result the desktop checks every stored cell vector
against `−K∇T` from that cell's solved temperatures and the staged
conductivity, with a local roundoff allowance. A mismatched vector is
rejected even if the nodal temperatures and global heat budget are
unchanged. A previously accepted result stays available. Export then
verifies the accepted VTK bytes before publishing the CSV and leaves
the destination untouched if the source was changed or the write failed.

The menu action prepares large flux tables off the interface thread. You can
inspect the accepted view while it runs; another solve waits for the export.
Changing the model cancels an in-flight export. If the destination changes
while the table is being prepared, the application asks you to choose it
again instead of replacing the newer contents.


### Independent heat-flux consistency audit

For a native stationary box study and its ASCII VTK export, run:

```sh
python verification/verify_box_fourier.py /path/to/toxal-run \
  --project model.toxal --vtk solution.vtk
```

The check reconstructs the three cell gradients from the exported nodal
temperatures along the three axis-aligned steps of each P1 tetrahedron.
It compares `−K∇T` in W/m² with each stored vector, using the canonical
project conductivity (including off-diagonal terms) and a local roundoff
allowance. This complements the energy balance: exchanging two flux rows
leaves global vector statistics and the nodal field unchanged, but the
association with individual cells is then wrong. A mismatch exits nonzero
and identifies the first failing zero-based cell ID.

This is a consistency check for the existing native structured box export.
It is not a PDE residual or exact error bound, does not authenticate data,
does not certify the temperature field, and does not support imported
meshes or spatially varying conductivity. This script is an offline check
separate from the desktop acceptance check. Neither changes the solver
or VTK writer. Use `--self-test` to
run the three fixture models and the deliberately reordered-cell control.

### Coordinate-order regression for mixed conditions

Run `python verification/verify_box_axis_permutation.py build/toxal-run` (or
CTest `toxal_thermal_project_axis_permutation`). The test solves one ordinary
rectangular stationary box in all six axis orders. It consistently relabels
the geometry, grid, full conductivity tensor, and boundary conditions, then
maps VTK points, tetrahedra and flux vectors back to a single coordinate frame.
Source and prescribed outward power are independently checked against their
volume/area integrals. The accepted comparisons include node temperatures,
per-tetrahedron flux, and separate power terms, not just net heat balance.

A negative control deliberately leaves the conductivity tensor in its original
coordinate order. It still conserves total heat, but must be rejected by the
mapped field comparison. This is a coordinate-consistency regression, not a
continuum solution error estimate, an arbitrary rotated mesh guarantee, or
experimental validation.

### Geometric and conductivity similarity check

For the same steady box at spatial scale (s), and conductivity tensor scaled
by (a), set (K'=aK), (Q'=aQ/s^2), prescribed outward heat
flux (q_n'=a q_n/s), and convection coefficient (h'=a h/s).
Fixed and ambient temperatures are unchanged. The chain rule and
surface/volume scaling imply the same temperature at corresponding locations,
the complete signed flux vector scaled by (a/s), and every integrated
power term scaled by (as). The solver's absolute residual threshold is also
scaled by (as); the relative tolerance is unchanged.

Run `ctest --test-dir <build> -R toxal_thermal_project_dimensional_similarity -V`
or run `python verification/verify_box_dimensional_similarity.py <toxal-run>`
for JSON evidence. This invokes the native runner once at reference scale and
12 times on a matched 840-cell structured mesh (length factors 0.001,
0.03125, 8, 1000; conductivity factors 0.125, 1, 16). The fixture has an
off-diagonal conductivity tensor, negative generation, fixed temperature,
two films and signed Neumann conditions. The generation and total prescribed
Neumann power also have independent analytic checks. An extra deliberate
input error (film coefficients left unscaled) checks that field comparisons
reject a globally balanced but physically different solution. This is
same-equation discrete verification, not an estimate of continuum error,
experimental accuracy, or a rule for rescaling a real material.

### Temperature reference and weak thermal driving

For anchored boxes with boundary temperatures in a range of at most 2:1,
the stationary project runner solves for temperature rise above the coldest
anchor. The zero-start CG residual then reflects the thermal driving, not the
offset from absolute zero. Source and prescribed outward flux are unmodified.
The returned field and VTK remain absolute kelvin, and prescribed nodes are
restored exactly. CG residuals refer to the centered system; heat balance
and flux are evaluated from the returned field. Wider anchor ranges keep the
original absolute formulation. This does not remove conditioning or output
rounding limits and is not a physical validation of very high film coefficients.

Reproduce the analytic slab check with
`python verification/verify_centered_thermal_solve.py /path/to/toxal-run`.
It verifies equilibrium with free nodes, both signs of a small temperature
difference, a standard wall and a wide-range no-shift control. The high film
coefficient is a synthetic numerical stress case.


### Signed change of direction at two convection caps

Run the independent stationary-box verifier:

```sh
python3 verification/verify_film_role_switch.py /path/to/toxal-run
```

Unlike the source-free film-resistance cases, this fixture combines a
volumetric source (or sink) and two films with different coefficients.
With the slab coordinate x, uniform source S, conductivity k, and
T(x) = T(0) + b*x - S*x²/(2*k), outgoing heat flux at the left and
right caps is k*b and S*L - k*b, respectively. The verifier chooses
b immediately below, at, and above each zero crossing and derives the
second ambient from its Robin equation. It integrates each cap's film
power independently over the exported surface triangles, checks the
signed ledger, and compares centroid temperature and cell heat flux
to the continuous solution on two axial refinements. The exact-zero
reference is absolute-tolerance tested; a tiny signed roundoff residual
at that point is not a physical flow direction.

This tests 24 manufactured cases, not measurements. An intentionally
redistributed cap-power pair preserves the total but is rejected,
illustrating why an aggregate heat balance cannot establish local
boundary heat-flow direction. No solver equations are changed.

### Analytic all-free anisotropic wall with two convection caps

Run `python verification/verify_tensor_two_film.py build/toxal-run` to reproduce
the two-film check. For each normal axis, use an affine temperature field
`T = 320 K + slope * position[axis]` in a rectangular box with constant,
symmetric positive-definite conductivity. Fourier's law gives the full flux
vector as `-slope * K[:, axis]`. Both normal caps have different strictly
positive convection coefficients. Their ambient temperatures are chosen so
that `h*(T_surface - T_ambient)` equals the signed outward flux. The other
four faces have prescribed outward flux (including nonzero lateral components
from the off-diagonal tensor entries). No temperature is prescribed directly.

The check covers both flow directions, near-equilibrium loads, all three
axes, and two noncubic grids. It compares the temperature at every node and
all three components of the exported cell flux; each cap's signed convective
power is independently integrated using exterior triangles. This matters
because the two cap powers cancel and a zero total does not test the
individual powers. As a negative control, one conductivity cross term has its
sign reversed while the boundary recipe is left unchanged. The altered
material still balances power globally but fails the manufactured field.
This is an affine regression, not an accuracy claim for general nonuniform
temperature fields, unrelated boundary models, or hardware measurements.

### Combined thermal loads: superposition check

For fixed conductivity (scalar or tensor), mesh, boundary types, and film
coefficients, the discrete stationary box response is affine in uniform
source density, prescribed flux, film ambient temperature, and prescribed
temperature. Compare each new field to the sum of the corresponding
single-load **increments** about a nonuniform reference, not to a sum of
absolute temperatures. Flux vectors and signed powers obey the same
incremental rule, but maximum temperatures and iteration counts need not.

Run `ctest --test-dir <build> -R toxal_thermal_project_load_superposition -V`
or `python verification/verify_box_load_superposition.py <toxal-run>`.
The test runs 29 native solves: two grids, two conductivity models, four
independent perturbations per reference, two combined load cases per
configuration, plus a wrong-flux-sign control. Compare every mesh node,
every cell's three-component Fourier flux, and each signed power term.
The negative control solves a different flux direction and still conserves
energy; it must fail the intended-field comparison. This is a regression
check for the linear model, not a general discretization error bound or a
test of nonlinear radiation or temperature-dependent materials.

### CG preconditioner agreement on an anisotropic wall

Run `ctest --test-dir <build> -R toxal_thermal_project_preconditioner_agreement -V`.
This native regression compares unpreconditioned CG, Jacobi, and IC0 at
identical tight tolerances on two stationary walls, one regular and one
thin with strongly coupled conductivity. The independent temperature is
linear along X. The tensor gives a full vector flux, so the transverse
faces use the corresponding signed normal components as prescribed loads.
The opposing faces cancel in global power but must not erase either
transverse component of the exported cell vectors.

The benchmark checks every node and full cell vector against the analytic
solution and against unpreconditioned CG. It records iteration counts but
does not use them as timing or as an acceptance threshold. An intentionally
loose case demonstrates that meeting a requested CG tolerance does not
guarantee an accurate temperature field. Results are fixture-specific;
the comparison does not promise that a given preconditioner is always
faster or that the chosen tolerance is sufficient for another model.

### Measuring the cost of optional VTK export

Run `python verification/benchmark_box_cli_export.py <toxal-run> --csv new.csv`
to compare paired invocations on the same anisotropic box inputs. The script
checks the temperatures and cell fluxes against the analytical wall before
timing. Each measured pair must reproduce the same iteration and residual
report; every timed VTK output must match the validated warm-up bytes.
By default there are seven pairs per grid and preconditioner, with seeded
shuffling of preconditioners and solve/export order. Raw paired samples and
median differences in milliseconds are available in CSV and JSON.

These are warmed end-to-end CLI timings: launch, mesh and solve, reporting,
and optional VTK generation/write through the OS page cache. They do not
measure the solver kernel or output throughput in isolation, durable
storage, desktop validation, or performance on another computer. Do not
use elapsed time as a correctness or CI gate; use the companion numerical
preconditioner test for deterministic regression checks.
