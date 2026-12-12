# Experimental C++ SDK install and consumer verification

TOXAL's C++20 core can be installed as a relocatable CMake package. This is a **development SDK**, not a commercial, ABI-stable, or safety-certified release. The project's license is not finalized; do not infer redistribution rights from install support.

## Build and install

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_TESTS=ON
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure
cmake --install build --config Release --prefix ./toxal-sdk
```

The install contains the public headers, compiled core library, CMake package, `toxal-run` process and the native wall project. Test binaries and compiled numerical examples remain in the build tree. On Windows multi-configuration generators use `--config Release` as shown.

## Use in a separate CMake project

```cmake
cmake_minimum_required(VERSION 3.20)
project(Consumer LANGUAGES CXX)
find_package(TOXAL 0.8 CONFIG REQUIRED)
add_executable(consumer main.cpp)
target_link_libraries(consumer PRIVATE TOXAL::Core)
```

Configure with `-DCMAKE_PREFIX_PATH=/absolute/path/to/toxal-sdk`, or set `TOXAL_DIR` to its installed CMake package directory. Consumers inherit the C++20 requirement through the exported target.

For a reproducible compile/link/runtime test, configure and run `tests/package_consumer` in a *separate build directory* with that prefix. Hosted CI performs this check on Windows and Linux, not just a source-tree example build.

## Relocating a shared SDK

Configure with `-DBUILD_SHARED_LIBS=ON` to build a shared core. On Linux, the installed runner resolves the core relative to its executable location using an ELF origin-relative search path. On Windows the runtime DLL is installed beside `toxal-run.exe`. Moving the entire SDK prefix preserves their relationship, including configurations that use relative, nondefault `CMAKE_INSTALL_BINDIR` and `CMAKE_INSTALL_LIBDIR`. Downstream Windows executables installed elsewhere need the SDK runtime directory on their DLL search path.

~~~sh
cmake -S . -B build-shared -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON -DTOXAL_BUILD_EXAMPLES=OFF -DTOXAL_BUILD_TESTS=OFF
cmake --build build-shared --config Release --parallel
python verification/verify_relocated_thermal_runner.py build-shared
~~~

The check installs to a temporary prefix containing spaces, moves it, runs an independent physical wall comparison and builds and tests a separate SDK consumer. On Linux it also resolves the loaded library to the moved installation.

## Compatibility and release status

The package version is `0.8.0`, using same-minor package version compatibility while pre-1.0. There is no stable ABI guarantee. Follow the actual installed library's release criteria and license review before any commercial use. The installed public headers include steady and transient 3D heat, Gmsh 2.2/4.1 import, conduction flux postprocessing, the VTK writer, the native stationary thermal project interface and the existing 1D and 2D APIs. See the [thermal project scope](THERMAL_PROJECT.md).

## Upgrading to the current product name

Use `toxal-run` and `toxal-desktop` after reinstalling the application.
Native consumers use `find_package(TOXAL CONFIG REQUIRED)`,
`TOXAL::Core`, headers under `<toxal/...>`, and the `toxal::`
C++ namespace. Rebuild existing consumers after migrating imports and
target names; the old C++ ABI and command names are not aliases.

Create new projects with the `.toxal` extension. The current reader and
desktop can still open project files written by earlier releases, and the
checkpoint readers accept the exact earlier signatures without
weakening version, mesh, or integrity validation. New project and
checkpoint output uses the current format name. Keep original copies
if you still need to open the files with an earlier executable.

## Inspect an externally generated tetrahedral mesh

The installed runner can inspect a local Gmsh mesh before setting up a study:

```sh
toxal-run inspect-mesh part.msh --min-mean-ratio 0.20
```

It uses the SDK's existing Gmsh 2.2/4.1 ASCII first-order tetrahedral reader.
This interactive command accepts regular files of up to 16 MiB. It performs no
CAD conversion, meshing or solve. Coordinates are not rescaled; bounds and
volume use the input units and their cube. Use metres for thermal studies.

The ASCII response starts with `TOXAL_MESH 1`. Fixed records are `nodes`,
`tetrahedra`, `exterior_faces`, `bounds_min` and `bounds_max` (XYZ triples),
`volume`, `minimum_mean_ratio`, `minimum_dihedral_degrees`, and
`worst_tetrahedron` (the first, zero-based minimum-mean-ratio element). Then
each sorted `group DIMENSION TAG COUNT NAME_HEX` row reports the count of
exterior triangles (dimension 2) or tetrahedra (dimension 3) with that physical
tag. Tag 0 is unassigned. The name stores original bytes as lowercase hex
(normally UTF-8), or `-` when no name exists. Declared but unused groups are
not listed. The runner exits nonzero and emits no success record for invalid
meshes or if the optional threshold in (0, 1] is not met.

## Solve a tagged mesh reference case

The installed runner can solve a bounded, homogeneous isotropic stationary case
without the compiled examples. Use the exterior surface tags reported by
`inspect-mesh`:

```sh
toxal-run solve-mesh part.msh --conductivity 2 --temperature 101 400 \
    --temperature 102 300 --vtk temperature.vtk --min-mean-ratio 0.20
```

You can also select exterior physical surfaces by their exact Gmsh names,
for example `--temperature "Hot side" 400`. Names are case-sensitive and may
contain spaces or UTF-8 characters. Use a numeric tag if two surfaces have
the same name. Volume group names are not temperature boundaries.

Supply coordinates in metres, conductivity in W/(m·K), and temperatures
in kelvin. Supply at least two `--temperature TAG_OR_NAME T` entries;
repeat the option before `--vtk` to prescribe additional surfaces. The
resolved positive physical tags must be distinct and present on exterior
triangles; faces without a temperature assignment are insulated. Adjacent
surfaces can share vertices if their assigned temperatures agree.
There is no heat source, and the conductivity is a single constant, regardless
of original volume tags. Every connected component must have a prescribed
temperature. Conflicting values on shared vertices are rejected.

The existing 16 MiB interactive file limit applies, with an additional
196,608-tetrahedron and 10,000-CG-iteration ceiling for this command. A successful
solve atomically writes a VTK field (temperature, cell-averaged heat flux and
original volume IDs) and prints the versioned `TOXAL_MESH_RESULT 1` summary:
node and tetrahedron counts, iteration count, linear residual, temperature
bounds in K, assembled balance defect, and maximum free-equation residual.
Pass `--report-surface-flux` after the VTK path to append sorted rows
`raw_p1_surface_flux TAG TRIANGLES AREA_M2 OUTWARD_W` to the success summary.
Tag 0 collects untagged exterior triangles. Positive power leaves the domain
and negative power enters it. These heat rates integrate the raw P1 flux of
each adjacent tetrahedron over its exterior triangle; they are not nodal
reactions or equilibrated fluxes. In a coarse or nonaffine problem, their
sum need not match the assembled energy balance, and raw values on nominally
insulated surfaces need not be exactly zero. The default summary and VTK
output are unchanged when the option is omitted.

It does not attach the mesh to a native project or to the desktop. Source terms,
mixed materials, other boundary types, and native CAD are not part of
this reference workflow.
