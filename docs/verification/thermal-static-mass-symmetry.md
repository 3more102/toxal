# Static tetrahedral heat mass symmetry

This verification uses the production thermal solver, without the experimental
reference encoding or any change to IC(0) tolerances. The fix is commit `828fb1c`,
based directly on upstream `45ec66e57ebe080020898a92144975903c671059`.

Both static-capacity assembly branches previously copied the lower triangle
row by row as they emitted entries. The upper triplets were already copied
into the output vector by the time the corresponding lower entries were
mirrored. Since floating-point multiplication is not associative, the two
orderings of the shape-function factors need not round alike. Mirroring the
whole local matrix before emission gives both entries the same contribution
from each cell in the same assembly order. No public API or checkpoint
format changes; a few upper-entry low bits can change. This does not change
Robin-film integration or claim that all possible IC(0) inputs are suitable.

The unit regression covers both static and time-dependent conductivity
with spatial and per-cell static capacity. It checks exact symmetry, positive
nonzero entries and the integrated capacity. It is the only failure among
21 targeted thermal tests when linked against the unmodified assembly.
With the fix all 52 CTest entries pass, including the grouped 468 unit tests.

The standalone public adaptive-solver case has 24,576 tetrahedra and mixed
static/time-dependent Dirichlet, Robin and Neumann data:

| Build | Unequal directed mass pairs / 67,881 entries | Adaptive IC(0) | Max final IC(0) vs Jacobi | Max IC(0) heat-balance residual |
| --- | ---: | --- | ---: | ---: |
| GNU 14.2 baseline | 11,060 | rejects CSR at row 556 | n/a | n/a |
| GNU 14.2 candidate | 0 | 53 accepted, 7 rejected | 1.20e-11 K | 1.02e-12 J |
| binary64 long-double assembly, baseline | 11,060 | rejects CSR at row 556 | n/a | n/a |
| binary64 long-double assembly, candidate | 0 | 53 accepted, 7 rejected | 1.20e-11 K | 2.58e-12 J |

The largest baseline mass transposition defect was 2.5411e-21. The
binary64-long-double probe recompiles only the transient thermal translation
unit using GNU `-mlong-double-64`, then links the same production library.
It is not a native Windows test.

Run from the project root after a Release build:

```sh
c++ -std=c++20 -O3 -DNDEBUG -Iinclude \
  verification/experiments/verify_static_thermal_mass_symmetry.cpp \
  build/libtoxal_core.a -o build/verify_static_thermal_mass_symmetry
build/verify_static_thermal_mass_symmetry
```

Add `--matrix` to print only the CSR symmetry audit. To reproduce the old
failure using the same binary dependencies, compile the original
`src/fem/transient_heat_3d.cpp` from the upstream commit (with `-Iinclude
-Isrc/fem`) and link that object before the archive in the command above.

## Fixed-step row-21 reproduction

A separate comparison captured a CN step of 0.00027163046648683183 s
whose free-node pair (21,22) was rejected by stock IC(0). Robin
contributions to this pair are zero at both endpoints. The original mass
values are 2.3791138601213685e-6 and 2.3791138601213693e-6; conductivity is
-0.017496744791666675 in both directions. The resulting 8.47e-22 mismatch
is roughly 3.04e-13 relative to the near-cancelled entry, greater than
IC(0)'s unchanged 64-epsilon check. Unlike an entire adaptive timeline,
this case is insensitive to how a controller arrived at that step.

Run the same standalone verifier with `--cancellation-step`. It reproduces
the upstream failure at row 21 and confirms the local candidate succeeds
under both native GNU and binary64 long-double thermal assembly. In each
build, the candidate matches the scalar reconstruction exactly and
differs by at most 4.52e-11 K from Jacobi. The heat-balance defect is
1.84e-14 J native and 1.39e-12 J in the binary64 assembly probe.
This is an evidence-only follow-up to the same production candidate.
See the [pair values](thermal-static-mass-row21.csv).

## Production-scale static-capacity analytical stress

The standalone wide verifier uses the public CN/IC(0) solve with
786,432 cells and spatially varying static capacity. The exact layered
temperature and integrated energy are evaluated independently. Both the
original and candidate pass at conductivity contrast 1e4:1: 308 total
CG iterations, maximum field error 8.88e-10 K, storage error 1.89e-7 J,
reaction error 5.20e-7 J, heat-balance defect below 5.06e-7 J. Both
miss the same 1e-6 J physical acceptance gate at 1e6:1 with relative
CG tolerance 1e-12, although CG says it converged in 304 iterations.
The measured candidate reaction error is 2.95e-5 J. This is a separate
absolute-state output limit, not a restored symmetry failure. No
physical acceptance gate was relaxed.

Build `verify_static_thermal_mass_wide.cpp` in place of the standalone
matrix experiment to repeat either case; use `--high` for the deliberately
strict 1e6:1 probe. Expected baseline and candidate outcomes are in
[the wide results](thermal-static-mass-wide.csv).

With `--high-tight` (relative tolerance 1e-14), both assemblies throw
at step 1 after reaching the 4,000-iteration limit. There is no qualified
1e6:1 result from merely tightening the CG tolerance. This contrast
fixture is a useful follow-up for explicit physical-output acceptance.
