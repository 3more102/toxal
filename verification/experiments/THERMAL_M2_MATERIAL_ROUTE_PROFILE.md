# Cost of representing time-invariant heat materials as temporal callbacks

Controlled 3D Crank–Nicolson case: the same unit-cube mesh, constitutive values,
loads and exact solution go through four existing material routes. First
letter: conductivity tensor. Second: volumetric capacity. An 's' uses a
spatial callback; a 'd' uses the time API with a callback returning the same
value at every time. Spatial heterogeneity is real: tensor diagonal
[4+x,3,2] with off-diagonals [.5+x/4,-.25,.375]. Capacity is 1. The exact
temperature is T=2+x+2y+3z+t/4. Volumetric source is -1.25 because
div(K grad(T))=1.5. The x=0 face is Dirichlet, x=1 is a film with inward flux
5.75, and opposing transverse Neumann faces cancel in the integrated budget.
All cases use three accepted 0.5-second macrosteps and six accepted half solves.

The probe requires an independently checked field and every integrated
energy term within 1e-8 K or J, and enforces exact published times. A canonical
field fingerprint compares all four published fields in the measurement set.
This is not a solver change or a proposal to reclassify genuinely dynamic
material data. Static representation is appropriate only when invariance
in time is known from the model.

Fresh process per sample, Linux Release GCC 14.2, Xeon Platinum 8573C, CPU 8,
1 GiB virtual address limit. Three rounds per mesh, rotating order (ss/sd/ds/dd,
dd/ds/sd/ss, ds/ss/dd/sd); no compilation or test process running during the
samples. Time covers solver call including the common verification callback;
RSS is process high-water mark, not an incremental allocation measure.
Scalar callback counters are included equally in all paths and characterize the
current serial evaluator.

| Tetrahedra | Route | Median solver s | Median peak RSS KiB |
|---:|:---:|---:|---:|
| 196,608 | ss | 2.879702 | 53,652 |
| 196,608 | sd | 3.689407 | 90,904 |
| 196,608 | ds | 4.554577 | 90,364 |
| 196,608 | dd | 5.322595 | 126,100 |
| 663,552 | ss | 12.366124 | 177,460 |
| 663,552 | sd | 15.795275 | 301,564 |
| 663,552 | ds | 18.239601 | 299,716 |
| 663,552 | dd | 21.245041 | 418,396 |

All 24 samples passed. For each mesh, fingerprints agree on every route
and repetition. Largest grid: 117,649 nodes and 115,248 free temperatures;
maximum temperature error 7.63e-13 K, maximum independent ledger error
6.52e-13 J. Using static instead of temporal representations for these
time-invariant inputs reduced median time by 41.8% and peak RSS by 57.6%.
Each dynamic callback ran 15 times as often as its equivalent static
callback (39,813,120 vs 2,654,208 at the larger mesh). All cases built one
full-step and one half-step system operator, so exact operator reuse
alone did not avoid endpoint material work. The count corresponds to five
endpoint assemblies per equal macro trial, including repeated start/end
calls, vs one preparation pass. Callback and allocation costs are not
isolated by these measurements. Do not cache arbitrary time callbacks
without a determinism contract and a bounded memory design. A next
experiment can target endpoint assembly while preserving callback
invocation semantics and exact independent fields.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_TESTS=ON
cmake --build build --target toxal_adaptive_material_routes
ctest --test-dir build -R '^toxal_adaptive_material_route_' --output-on-failure
(ulimit -v 1048576; taskset -c 8 ./build/toxal_adaptive_material_routes 48 dd)
```

Select an available CPU instead of 8. Standard output contains deterministic
fields/counters; standard error contains elapsed seconds and Linux peak RSS.
