# Directional heat conduction on orthogonal 3D grids

The steady and transient Cartesian finite-volume entry points accept either
the existing per-cell scalar conductivity or three per-cell diagonal tensor
components in x/y/z order. Each normal face uses only its matching component,
with the existing series half-cell resistances and Robin film resistance.
The same discretization is used in adaptive and fixed-step integration.
The API does not accept rotated tensors, off-diagonal terms, temperature-
dependent properties or nonorthogonal grids. The added field changes the
layout of the problem struct; rebuild clients using the C++ library.

Tests include series resistances with two layers and a convective wall in
each orientation, matching scalar and diagonal isotropic outputs exactly,
malformed material data, and insulated anisotropic transient modes with
independent discrete eigenvalues and time amplification. The adaptive
test independently reconstructs amplification from the retained half steps
and checks that temperature-error rejects never enter the accepted ledger.

## Reproduce the numerical and scale witness

From the repository root after a Release build of toxal_core:

```sh
c++ -std=c++20 -O3 -DNDEBUG -Iinclude \
    verification/experiments/verify_fvm_diagonal_heat_3d.cpp \
    build/libtoxal_core.a -o verify-diagonal
for n in 8 16 32 96; do ./verify-diagonal "$n"; done
```

Columns are N, cells, API seconds, CG iterations, max exact-discrete
temperature error (K), max spatial error (K), global and worst-cell
energy defects (J). The spatial error compares against the continuum
eigenvalue using the **same** time integrator/steps to isolate spatial
error. This is not a continuum-time error claim.

At N=8, 16, 32 the spatial errors were 0.00377362, 0.000986881 and
0.000249498 K (observed orders 1.94 and 1.98). At N=96, the 884,736-cell
eight-step run had exact-discrete error 1.71e-13 K, global energy defect
3.55e-17 J and maximum local defect 9.61e-18 J. The observed API time
was 8.761 s and peak process RSS 289,912 KiB (Linux, GCC 14.2, one pinned
CPU; not an endurance run or a competitor comparison). In two alternating
pairs on the existing scalar N=64 witness, the full temperature/ledger
fingerprint was exactly unchanged; median times and RSS were effectively
equal. Diagonal input adds 16 bytes per cell relative to scalar input.
