# Conductivity-parameter box screening on anchored finite thermal P1 models

The solver encloses compliance and an arbitrary signed nodal functional for a fixed native-rounded affine source and nonnegative conductivity modes on a continuous real parameter box. It obtains outward-rounded conductivity corners, then primal and signed adjoint endpoint solutions with discrete residual/coercivity certificates. Loewner inverse ordering bounds compliance. For a given primal load b and functional w the inverse-difference Cauchy inequality bounds cross-response variation around the endpoint midpoint without assuming monotonicity of signed w. The adaptive partition keeps an exhaustive interior-disjoint cover on budget stops and explicitly reports unavailable endpoint data. It does not certify continuum discretization error, a physical device, or arbitrary material uncertainty.

Jan 1 native O1/O2 scoped replay: 8/8 tests in each build (5 retained + 3 new). Synthetic two coupled tetrahedra, 24 boxes per replay, 168 final leaves, 13 actually split, 18 budget stops. Independent SciPy dense P1 assembly and direct solve at corners and seeded interior samples: 4,872 comparisons per replay, minimum observed enclosure slack 1.80966e-14. All leaves cover root measure without interior overlap in active dimensions. CSV byte-identical between O1 and O2. Signed and positive functional controls, degenerate and one-dimensional boxes, reversed and unanchored input rejection, native solve-budget root retention. Numerical samples support the implemented finite model certificate but do not replace its proof or imply physical validation.

Replay from repo checkout:
```sh
bash verification/experiments/thermal_conductivity_box_3d/run.sh . NEW_OUTPUT O2
python verification/experiments/thermal_conductivity_box_3d/oracle.py NEW_OUTPUT/leaves.csv
```
Use a fresh output directory for each compiler configuration. The scoped run builds only the required native translation units and tests, not the whole application.
