# Conforming interior interfaces in imported Gmsh meshes

A conforming tetrahedral multi-material mesh may contain explicitly tagged
triangles between volumes. Previously the importer rejected these triangles
because only outward exterior surface elements were admitted. The default
strict import is unchanged; an opt-in path now preserves internal interface
metadata instead of dropping it or treating it as a boundary.

## Native example workflow

From a configured build including examples:

```sh
./build/toxal_gmsh_diffusion_3d examples/gmsh_diffusion_3d/tagged_interface_wall.msh \
    --include-interior-interfaces --check-mesh

./build/toxal_gmsh_diffusion_3d examples/gmsh_diffusion_3d/tagged_interface_wall.msh \
    --include-interior-interfaces \
    --material "layer one" 2 --material "layer two" 6 \
    --temperature hot 400 --temperature cold 300 \
    --flux-report --balance-report --jump-report --vtk wall.vtk
```

The option belongs immediately after the mesh filename. Import still
validates all tetrahedral topology and rejects orphan, duplicate or folded
surface/cell data. Interface reports count explicit triangles by physical
tag and unordered adjacent volume-tag pair. A selected exterior temperature,
flux or convection tag must not be used by any interior triangle.

The included synthetic 1 m cubical two-layer wall has two explicitly tagged
triangles at x = 0.5 m, joining material tags 11 and 22. In the declared
perfect-contact steady model, the series thermal resistance per unit area is
0.5/2 + 0.5/6 m²K/W; heat flux is 300 W/m² and the interface temperature is
325 K. This is an analytical model, not a physical device validation.

With examples enabled (the default), the SDK installs the native
`toxal_gmsh_diffusion_3d` executable, exported CMake target
`TOXAL::GmshDiffusion3D`, and the tutorial files. Set `SDK` to the
installed prefix (or a relocated prefix, including paths containing spaces):

```sh
"$SDK/bin/toxal_gmsh_diffusion_3d" "$SDK/share/toxal/meshes/tagged_interface_wall.msh" \
    --include-interior-interfaces \
    --material "layer one" 2 --material "layer two" 6 \
    --temperature hot 400 --temperature cold 300 \
    --flux-report --balance-report --vtk wall.vtk
```

The package also exposes `TOXAL_MESH_EXAMPLE_DIR`,
`TOXAL_DOCUMENTATION_DIR` and `TOXAL_VERIFICATION_DIR` to CMake consumers.
When examples are disabled (`TOXAL_BUILD_EXAMPLES=OFF`), the C++ SDK,
fixtures, guide and reference CSV remain installed, but the example
executable/imported target is intentionally absent. The existing
installed `toxal-run` and desktop mesh workflow still use strict import;
interface opt-in is exposed by the C++ SDK and the separately installed
Gmsh example.

## SDK

```cpp
std::ifstream mesh("tagged_interface_wall.msh");
std::vector<toxal::io::GmshInteriorInterface3D> interfaces;
auto imported = toxal::io::read_gmsh_tetrahedra(mesh, interfaces);
```

The equivalent MSH 2.2-specific overload is also available. Each record
contains sorted zero-based vertex indices, two incident zero-based cell
indices in increasing cell order, and its physical tag (zero when no
physical tag is specified). This order is deterministic for a given imported
mesh, not a normal direction or orientation contract. The output vector is
replaced on successful import, including clearing it when empty; on an
exception the caller's preceding metadata is preserved. Exported exterior
faces and physical tags follow the original contract. Existing public
returned mesh type and one-argument overload are unchanged.

Both supported ASCII MSH formats retain the existing restrictions:
first-order simplices, one physical group per entity (4.1), finite coordinates,
validated face ownership, no partitioned or high-order metadata. Negative
2.2 physical group IDs are rejected consistently with 4.1, while zero
remains the absence-of-physical-group marker.

## Verification and limitations

`verification/verify_gmsh_interior_interfaces.py` independently enumerates
face owners from synthetic tetrahedra, produces both MSH formats and checks
the actual native multi-material conduction example. It verifies every
returned nodal temperature and cell flux component against the analytical
piecewise-affine field, boundary rates and energy balance, exact repeated
outputs, strict-default rejection, failure preservation and orphan/mixed-group
rejection. The CSV in
[verification/gmsh-interior-interfaces/layered-reference.csv](verification/gmsh-interior-interfaces/layered-reference.csv)
contains the 24 case results, not fabricated laboratory results. These
files, the synthetic MSH fixture and the verification scripts are installed
as a coherent reference package. To rerun the installed numerical test:

```sh
python -B "$SDK/share/toxal/verification/verify_installed_gmsh_sdk.py" \
    "$SDK/bin/toxal_gmsh_diffusion_3d" \
    "$SDK/share/toxal/meshes" "$SDK/share/toxal/docs" \
    "$SDK/share/toxal/verification"
```

This runs the native example and the 24-case independent analytical sweep
from the installed paths and validates the shipped reference dataset. Use
`--gmsh /path/to/gmsh` to additionally generate a conforming mesh directly
from the included OpenCASCADE `gmsh_interface_wall.geo` in both supported
MSH formats and check every temperature and flux against the same analytical
wall solution. The external Gmsh executable is optional and is **not**
bundled with TOXAL. Counts and numerical roundoff may vary by Gmsh version,
mesh density, compiler and platform; this verifier tests numerical
tolerances rather than assuming cross-platform byte-identical results.

Metadata does **not** apply contact resistance, an internal heat-source
boundary, separate temperatures or flux jump conditions. Nonconforming
interfaces, arbitrary geometric overlap detection, imported surface
permeability and physical hardware validation are not included. Internal
triangles not explicitly recorded in the source mesh are not added to the
metadata vector. The volume solver and existing interior flux-jump diagnostic
are unchanged.
