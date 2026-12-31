# T20 integrated passive thermal-to-elastic reproducibility fixture

This regression exercises T02 nonmatching Cartesian heat projection and the
reduced-constraint P1 stationary diffusion implementation together. It also
runs T18's public one-way thermoelastic wrapper on the mapped **cell-average**
source route. T18 does not accept assembled nodal heating; its cell-average
route is intentionally separate from the exact consistent nodal-load route.
The latter is connected manually to the existing native elasticity solver
using the exact P1 cell mean minus 300 K. Never use both source representations
simultaneously.

Three resolutions (2,4,8 subdivisions per axis), three constraint patterns
(two opposite faces, an added lateral face, every node), and two load
representations produce 18 configurations. The nonzero boundary field
(300+5z+3x) tests reduced lifting; the all-constrained case exercises its
fallback. An independent additional uniform source (2 W/m³) tests additive
source handling. The Cartesian source is synthetic, 27.63 W total;
generated power is 29.63 W. All displacement components are restrained
as an analytic stress/energy verification fixture, not a physical device.
No material sensitivity, contact or bidirectional deformation claim.

Run against an integrated checkout and its CMake-built native static library:

```bash
bash run_cross.sh /path/to/source /path/to/libtoxal_core.a /tmp/cross-report
```

The two runs must produce byte-identical science CSV files. The oracle uses
an independent SciPy sparse stiffness assembly from tetra coordinates,
with exact affine shape gradients and prescribed-column lifting, and the
fully clamped isotropic constitutive formula. The original T02 full science
driver (18 geometry/optics cases) is separately rerun; compare outputs with
the original qualified source reference using `compare.py`. Original
Cartesian and nodal-load outputs retain the independent geometry/optics
oracle from T02. The new wrapper uses exactly its cell-average route;
it does not turn the exact nodal path into an equivalent approximation.
Host runtime and RSS are observational; this is software-only synthetic
numerical verification.
