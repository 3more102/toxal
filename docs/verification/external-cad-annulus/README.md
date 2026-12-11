# External STEP-to-mesh annular heat verification

This is a verified interoperability case, not native CAD editing in Toxal.
It uses externally available Gmsh Python bindings to write and re-import a
STEP annulus through OpenCASCADE, then builds two first-order tetrahedral
ASCII MSH 4.1 meshes. The Toxal command loads the named physical volume
and the named hot, cold and insulated surfaces. Gmsh is optional and is
not bundled with Toxal or required by its core build.

For a 1 m long annulus (outer radius 0.5 m, inner radius 0.25 m),
use thermal conductivity 2 W/(m·K); fix the end temperatures at 400 K
and 300 K, and insulate both cylindrical surfaces. The independent
temperature is `400 - 100 z` K and each cap has heat-flow magnitude
`200 π (0.5² - 0.25²) ≈ 117.809725 W`. The curved faces are tessellated,
so the raw facet flux is compared to the analytic caps separately from the
assembled FEM balance.

Two Linux runs with external Gmsh 4.15.2 produced identical JSON. At
715 and 4,481 tetrahedra, nodal RMS errors were 0.0166941 and 0.00454774 K.
The maximum cap-flow errors were 0.0727% and 0.0565%; FEM energy balance
was within 8.28e-12 W. Raising the quality floor from 0.30 to 0.50 fails
before writing any result. These numbers apply only to this reference
case, not arbitrary STEP solids.

Run using a Python environment that already provides compatible external
Gmsh bindings and a Release Toxal build with examples enabled:

```sh
python verification/verify_external_cad_annulus_3d.py \
    ./build/toxal_gmsh_diffusion_3d --json annulus-measurements.json
```

[Measured results](measurements.json).
