# Toxal Multiphysics

![Toxal Multiphysics. Model it. Solve it. Check it. An illustrated warm-to-cool finite-element mesh.](docs/assets/readme/toxal-hero.svg)

**Run a heat-transfer study, inspect its temperature field, and check where the energy went.** Toxal is a C++20 finite-element SDK for Windows and Linux, with a native thermal runner and a Qt desktop client.

[Run the wall example](#run-your-first-study) · [See the desktop](#from-model-to-result) · [Check the evidence](#numerical-evidence) · [Use the SDK](#embed-the-solver)

## From model to result

[![Actual Toxal Thermal screenshot: wall boundary settings, a temperature slice from 325 K to 400 K, and a 362.5 K probe.](docs/assets/readme/wall.webp)](docs/assets/readme/wall.webp)

**Convecting wall:** the desktop probe reads **362.5 K** halfway through the wall. The cold face reaches **325 K**, with **75 W** transferred by convection. Those are results from the bundled model and match its [analytical solution](docs/THERMAL_PROJECT.md).

| Internally heated cube | Anisotropic wall |
| --- | --- |
| [![A cross-section through the heated cube, with a 301.67643 K center probe.](docs/assets/readme/heated-cube.webp)](docs/assets/readme/heated-cube.webp) | [![Six tensor conductivity entries and the solved temperature slice.](docs/assets/readme/material-tensor.webp)](docs/assets/readme/material-tensor.webp) |
| Inspect the temperature rise from a volumetric heat source. | Set the material tensor and probe the resulting field. |

[View the Gmsh study and capture details](docs/THERMAL_GALLERY.md) · [Install Toxal Thermal](docs/THERMAL_DESKTOP.md#development-installation)

## Run your first study

Install a **C++20 compiler** (GCC 11+, Clang 14+, or MSVC 2022), **CMake 3.21+**, and **Ninja**. Python 3 enables additional verification checks. The commands below use the development review branch shown here.

```bash
git clone --branch review/thermal-checkpoints https://github.com/3more102/toxal.git
cd toxal
cmake --preset default
cmake --build --preset default
./build/toxal-run solve examples/projects/convecting_wall.toxal --vtk wall.vtk
```

On Windows with the Ninja preset, replace `./build/toxal-run` with `.\build\toxal-run.exe`. Open `wall.vtk` in **ParaView** to inspect the exported field, or open the same `.toxal` file in the desktop app to probe the result. No external mesher is needed for this example.

<details>
<summary>Build without Ninja or run the verification suite</summary>

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure
```

With a multi-configuration generator such as Visual Studio, the executable is typically in `build/Release/`. With Ninja, you can also use `ctest --preset default`.

</details>

## Numerical evidence

| Reference problem | Result | Reproduce |
| --- | --- | --- |
| Convecting wall, built-in mesh | **325 K** cold face; **75 W** convective transfer | [Project and analytical derivation](docs/THERMAL_PROJECT.md) |
| Layered wall, tagged Gmsh mesh | **340 K** at the interface; **240 W** through the 1 m² wall | [Mesh, boundaries, and commands](docs/STEADY_CONDUCTION_3D.md) |
| Nonlinear conduction with a manufactured quadratic material law | On **196,608 tetrahedra**, the optional four-point rule reduced maximum nodal error from **1.24 × 10⁻⁵ to 2.94 × 10⁻¹¹ K**; wall time went from **6.20 to 6.58 s** in one matched Linux run | [Reference solution, tolerances, and raw methodology](docs/verification/thermal-m2-nonlinear-conductivity-quadrature.md) |

These are specific verification cases, not general accuracy or performance guarantees. See the [verification plan](docs/VERIFICATION_PLAN.md) for convergence, conservation and failure checks.

## What you can run

| Workflow | Scope |
| --- | --- |
| **Heat transfer** | [Steady 3D conduction](docs/STEADY_CONDUCTION_3D.md) with scalar or tensor materials and mixed boundaries; [3D transient heat](docs/TRANSIENT_HEAT_3D.md), [adaptive stepping](docs/ADAPTIVE_HEAT_3D.md), and [restart](docs/THERMAL_CHECKPOINT_3D.md) |
| **Geometry and results** | First-order Gmsh MSH 2.2/4.1 ASCII, mesh inspection, VTK/PVD output, and [optional external Gmsh conversion](docs/THERMAL_DESKTOP.md#optional-step-conversion-before-opening-the-thermal-dialog) for supported STEP solids. This is not native CAD editing. |
| **Other physics and research APIs** | [Electrostatics](docs/ELECTROSTATICS_3D.md), [electrothermal coupling](docs/ADAPTIVE_TRANSIENT_ELECTROTHERMAL_3D.md), [linear elasticity](docs/LINEAR_ELASTICITY_3D.md), [waveguide modes](docs/WAVEGUIDE_MODES_2D.md), and [PEC cavity eigenmodes](docs/MAXWELL_CAVITY_3D.md). These are bounded experimental workflows, not general-purpose solvers. |
| **Numerical core** | P1/P2 finite elements where supported, CSR sparse algebra, CG, BiCGSTAB, restarted GMRES, and selected preconditioners. See the [architecture](docs/ARCHITECTURE.md) and [numerical conventions](docs/NUMERICAL_CONVENTIONS.md). |

## Embed the solver

Install the SDK from the build directory using `cmake --install build --config Release --prefix ./toxal-sdk`. In a separate C++20 project:

```cmake
find_package(TOXAL 0.8 CONFIG REQUIRED)
target_link_libraries(your_target PRIVATE TOXAL::Core)
```

Set `CMAKE_PREFIX_PATH` to the install prefix when configuring your project. [SDK installation and consumer tests](docs/SDK_INSTALL.md) · [Roadmap](docs/TOXAL_ROADMAP.md)

---

**Development SDK · Not production-qualified.** Verify results independently before relying on them for engineering decisions. The project is pre-1.0 with no stable API/ABI guarantee. A public repository does not grant redistribution rights; project-wide licensing and commercial distribution terms are not finalized. [Readiness and limits](docs/COMMERCIAL_READINESS.md)


For exact polynomial integration of differences between two nodal P1 fields
on the same tetrahedral mesh, see [P1 discrepancy norms](docs/P1_DISCREPANCY_3D.md).
This is an optional finite-dimensional verification tool, not a continuum
error certificate.

For exact integration of the anisotropic constitutive gap of represented
RT1 flux and nodal P1 fields, see [RT1 constitutive gap](docs/RT1_CONSTITUTIVE_GAP_3D.md).
This diagnostic does not establish equilibration or continuum error bounds.

For the exact finite polynomial strong/face residual of piecewise-affine SPD
tensor conductivity and a represented P1 field, see
[affine tensor residuals](docs/AFFINE_TENSOR_RESIDUAL_3D.md).

For exact polynomial affine Robin local face matrices and boundary heat
assembly, see [affine Robin operator](docs/AFFINE_ROBIN_OPERATOR_3D.md).
It is opt-in and leaves existing solver quadrature unchanged.

Stationary 3D diffusion now supports an opt-in positive degree-four
Robin face rule; see [stationary Robin quadrature](docs/STATIONARY_ROBIN_QUADRATURE_3D.md).
The degree-two default and transient/Neumann rules are preserved.

For analytic phase-tensor and thickness-path derivatives of the static periodic
laminate energy, see [anisotropic laminate energy sensitivity](docs/anisotropic_laminate_energy_sensitivity.md).
This is a fixed-mean-gradient mathematical cell model, not a device metric.

Run the fixed-mean-gradient static thermal laminate sensitivity model using
`toxal-run laminate-sensitivity PROJECT`; see the
[versioned CLI project format and JSON response](docs/CLI_LAMINATE_SENSITIVITY.md)
and [two-phase example](examples/laminate/two_phase.thermal-laminate).
