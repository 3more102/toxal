# Constant-cell P1 Gram reuse

The four-point tetrahedral rule has equal weights and P1 volume
gradients are constant within each tetrahedron. When the material is
already cell-constant, all four weighted Gram contributions are
identical. Compute one and retain the four additions, finite checks
and load callbacks in their original order. Spatial conductivity
callbacks still execute at each integration point. No mesh-wide
stiffness cache or constitutive approximation is introduced.

## Actual nonlinear 3D solve

Baseline: `b7a8bd4ce860ac05c9e90ebe3fe41a73a8d448c6`. Both Linux
Release binaries were built with GCC 14.2 and measured on logical CPU
0 of the same AMD EPYC 9V45. Three alternating before/after process
runs per case use the independent
[quadratic conductivity witness](thermal-m2-nonlinear-conductivity-quadrature.md).
The timed region includes mesh construction, initial temperature,
Picard iterations, linear solves and energy audit. The original
`centroid`/optional `degree-two` labels describe nonlinear conductivity
sampling; this change is to the subsequent P1 stiffness assembly, not
that sampling. [Raw observations](thermal-p1-cell-gram-ab.csv) retain all runs.

| Tetrahedra | Material rule | Median before (s) | Median after (s) | Peak RSS range across both binaries (KiB) |
|---:|---|---:|---:|---:|
| 24,576 | centroid | 0.583 | 0.600 | 10,652–10,684 |
| 196,608 | centroid | 5.892 | 5.444 | 67,172–67,244 |
| 196,608 | degree-two | 6.469 | 6.284 | 67,200–67,244 |

The 196,608-cell centroid process median fell 7.6%; no reduction was
established at 24,576 cells or in resident memory. The degree-two
runs showed substantial timing variability (up to 13.15 s), so the
median alone is not evidence of a stable speedup. No general timing
or memory claim follows from this host or three repeats.

All timed scientific stdout bytes matched within each same-rule case,
including the 18 Picard iterations, analytical error and reported
energy terms. An additional instrumented 196,608-cell DegreeTwo pair
compared all 35,937 nodal temperatures together with the six source,
boundary and storage energy doubles in binary: both 287,544-byte
files matched exactly, SHA-256
`6a938ff59e2e39a030627cf7434b532864ebd43029810523bd8e72c7ce80fe54`.
The instrumented volume-loop totals were 3.328/2.406 s for that one
pair, not a reproducibility or end-to-end timing claim.

Four existing witness outputs (fixed nonlinear, adaptive nonlinear,
mixed tensor, quadratic conductivity) still match their baseline
bytes. The steady regression checks both cell scalar and cell tensor
against equivalent spatial callbacks, requiring the same temperatures,
CG iterations, and source callback coordinates/order.

```sh
cmake --build build --config Release --target toxal_quadratic_conductivity_3d
taskset -c 0 ./build/toxal_quadratic_conductivity_3d 32 centroid
taskset -c 0 ./build/toxal_quadratic_conductivity_3d 32 degree-two
```
