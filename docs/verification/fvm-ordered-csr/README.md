# Direct canonical CSR assembly for Cartesian heat

The steady and transient 2D FVM operators have exactly one diagonal per
cell and two symmetric off-diagonal coefficients per internal face.
Sorted columns are known without looking up a single coefficient:
south, west, self, east, north, skipping missing neighbors. The
structured assembler now reserves that structural bound once and writes
row offsets, column indexes and values directly. The generic unordered
CSR builder remains unchanged for producers requiring reduction.

The ordered builder enforces strictly increasing in-range columns,
finite values, a bounded count and explicitly closed rows. It omits
either signed zero, keeps subnormals and permits empty rows. Grid-face
conductance, diagonal rounding, mass representability checks, boundary
source accumulation and solver options are unchanged. The final sparse
matrix is still ordinary CSR, with the same CG residual and physical
flux/energy gates. This does not change the FVM discretization, the MG
hierarchy or the three-dimensional tetrahedral FEM path.

## Numerical identity and controls

A standalone build of the previous translation unit and the direct
assembler shared the same Linux C++20 Release CSR and solver objects.
At 128 by 128 cells, a temporary assembly probe emitted dimensions,
nonzero count, each canonical `(row, column, binary64 value)` triple and
the steady RHS in native binary order. The old and new files were
identical with `cmp` on the layered/convective steady fixture and on the
transient Crank–Nicolson storage fixture. Numerical output columns also
agree exactly in the paired measurement fixtures below.

Unit cases verify canonical arrays against the triplet builder,
including empty rows and a subnormal. Negative controls exercise a
duplicate, a decreasing column, non-finite coefficient, out-of-range
column, extra or unfinished row and a too-small/overflowing reserve.

## Reproduce

From the repository root after a Linux Release build:

```sh
c++ -O3 -DNDEBUG -std=c++20 -Iinclude \
  verification/experiments/verify_fvm_heat_scale.cpp \
  /path/to/build/libtoxal_core.a -o /tmp/toxal-fvm-heat
c++ -O3 -DNDEBUG -std=c++20 -Iinclude \
  verification/experiments/verify_fvm_transient_scale.cpp \
  /path/to/build/libtoxal_core.a -o /tmp/toxal-fvm-time
taskset -c 8 /tmp/toxal-fvm-heat 384 mg
taskset -c 8 /tmp/toxal-fvm-time 384 mg
taskset -c 8 /tmp/toxal-fvm-heat 1024 mg
```

For the before/after comparison, build the previous FVM translation
unit against the same libraries, link it ahead of `libtoxal_core.a`,
and alternate run order. The assembly probe times allocation through
CSR finalization, including stationary RHS construction where
applicable. Timing excludes heat-grid preparation, the solver and
verification of the resulting field. End-to-end API time still
includes geometry, assembly, preconditioning, solves and heat audits.

## Measured Linux result

GCC 14.2 Release on one pinned logical CPU (CPU 8, Xeon Platinum
8573C). Four fresh-process pairs per configuration alternated order.
Both builds used the same MG mode, stopping criteria and fixture.
Assembly and API times are medians; paired reductions are medians of
within-pair ratios. Peak RSS is the maximum across each set of four.
The assembly speedup is not the full-simulation speedup.

| Fixture | DOF | Assembly old / new (s) | Paired assembly reduction | API old / new (s) | Paired API reduction | Peak RSS old / new (KiB) |
|:---|---:|---:|---:|---:|---:|---:|
| heat | 147,456 | 0.059940 / 0.009431 | 83.3% | 1.1875 / 1.1608 | 0.6% | 44,168 / 34,024 |
| heat | 1,048,576 | 0.600378 / 0.095503 | 84.1% | 11.8959 / 10.8488 | 7.1% | 304,520 / 231,704 |
| transient | 147,456 | 0.062282 / 0.011073 | 76.3% | 2.8661 / 3.0009 | 2.1% | 51,216 / 46,744 |

At 1,048,576 cells, peak RSS dropped by 23.9% with the same 155
iterations and 2.10e-9 K maximum error vs the analytical layered
plate. API times varied across trials, with much smaller differences
than assembly. The transient case confirmed the staged improvement
and lower RSS but is not evidence of a reliable full-API speedup.

Linux Release passed 577 unit cases and all 18 CTest groups with
examples off. Forty-seven focused CSR and FVM cases passed under
ASan/UBSan with leak detection off, and a separate executable built
against the installed archive completed its 1,024-cell smoke test.

## Fixed-memory witness

On a 1,536-by-1,536 layered plate (2,359,296 cells/DOFs), both
processes were limited to **600 MiB of virtual address space** and
pinned to CPU 8. The previous assembler exited with std::bad_alloc
before producing a matrix or solver field. The ordered path passed
the analytical temperature, wall flux and local/global balance
gates in 32.988 s, with 0.130 s spent assembling, 189 solver iterations
and a peak RSS of 513,580 KiB. The maximum temperature error was
2.54e-9 K, the maximum wall flux-density error was 7.99e-8 W/m²,
and the net wall and local heat defects were 3.78e-10 / 1.04e-10 W.
This is a single capped capacity witness, not a long-duration result
or a measurement of the minimum memory required.

```sh
(ulimit -v 614400; taskset -c 8 /tmp/toxal-fvm-heat 1536 mg)
```
