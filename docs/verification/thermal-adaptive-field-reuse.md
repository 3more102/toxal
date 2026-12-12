# Adaptive nonlinear heat: remove redundant problem copies

An adaptive macro-step uses a full backward-Euler solve and two half solves.
The accepted field from the second half remains the only field committed to
controller state. Previously the controller copied the complete problem to
substitute its accepted temperatures, and the second half copied it again to
substitute the midpoint temperatures. Both copies included mesh nodes, elements,
and boundary data. A private trial entry now accepts the initial field as a
separate read-only argument. Individual nonlinear solves still construct and
validate their own frozen problem as before. The public API and arithmetic are
unchanged.

The regression compares a controller starting from nonzero time against two
explicit public half solves, with a deliberately unusable template initial
field. The midpoint field differs from both endpoint fields. It checks exact
temperature and ledger agreement, storage audit agreement, and preservation of
the problem template. Existing rejection, checkpoint and rollback tests apply
unchanged.

## Linux reproduction

Build both the baseline (`d01acff0`) and the candidate in Release mode, with
static libraries. Compile the same standalone benchmark source against each
library:

```sh
c++ -O3 -std=c++20 -I "$source/include" \
  "$candidate/verification/experiments/benchmark_nonlinear_adaptive_field_3d.cpp" \
  "$build/libtoxal_core.a" -o "$exe"
"$exe" 32 > science.bin 2> performance.txt
sha256sum science.bin
```

Use 16, 32, 48, or 64 cells on each axis. The native FEM controller solves one
adaptive macro-step (three successful sub-solves) on a synthetic unit cube with
uniform 16 W/m³ heating, 4 J/(m³·K) capacity and insulated walls. The expected
temperature is 300.5 K at 0.125 s. The fixture checks analytical accuracy and
physical balance, and reports the full final field plus temporal and energy
diagnostics for exact comparison on the same machine. The performance record
contains solver seconds (excludes mesh generation) and peak process RSS in KiB
(includes mesh generation). These are small transient benchmarks, not endurance
or large-scale qualification.

## Measured Linux Release results

GCC 14.2, AMD EPYC 9V45. Three runs per build and size, interleaved.
All six scientific outputs at each size are byte-identical, including the
temperature field and both accepted half-step energy ledgers. The table uses
medians; small timing differences are not a demonstrated speed improvement.

| Tetrahedra | Nodes | Solver seconds before → after | Peak RSS KiB before → after | RSS reduction |
|---:|---:|---:|---:|---:|
| 24,576 | 4,913 | 0.324 → 0.322 | 11,676 → 9,756 | 16.4% |
| 196,608 | 35,937 | 2.721 → 2.672 | 76,408 → 61,940 | 18.9% |
| 663,552 | 117,649 | 9.951 → 10.035 | 253,940 → 205,188 | 19.2% |

The three baseline/candidate time ranges at 663,552 tetrahedra were
9.732–10.153 s and 9.811–10.126 s. Maximum nodal error at that size was
4.8602e-11 K (rounded upward); maximum absolute accepted half-step
balance residual was 8.2310e-11 J. The matched scientific SHA-256 was
`88da718255628d4b898ea7f61fc38baf5875039d917f7dc4e895c626d97f6e39`.
The native unit executable passed 671 cases, and three additional CTests
passed for manufactured nonlinear tensor and conductivity cases.

## 64³-cell scale check

Separate fresh builds of the baseline (`d01acff0`) and candidate
(`0b16f717`) used the same benchmark source with the 64 option enabled.
The compiler, hardware class, equations and acceptance gates above were
unchanged. This run advanced one macro-step to 0.125 s on **1,572,864
tetrahedra and 274,625 temperature unknowns** in each invocation.

| Metric | Baseline (median, range) | Candidate (median, range) |
|---|---:|---:|
| Solver wall time | 25.898 s (25.658–25.928) | 25.595 s (25.418–26.166) |
| Peak process RSS | 582,012 KiB (581,988–582,132) | 466,652 KiB (466,624–466,740) |

Three runs per build were interleaved. Median peak memory fell **19.8%**
(about 112.7 MiB lower); the elapsed-time ranges overlap. All six scientific
outputs matched byte for byte, with SHA-256
`11bb9b32fdaaf1a832ef19e7e81a9e707cc8bf931ba90903d9a4e5ad5ab73e97`.
Maximum nodal error was 2.263e-11 K, and the largest absolute balance
residual of either accepted half-step was 5.025e-11 J (rounded upward).
This is a completed PDE timestep, not a topology-only test or a continuous
endurance run.
