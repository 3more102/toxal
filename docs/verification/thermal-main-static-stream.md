# Streamed preparation of static 3D heat operators

The local candidate extends the ABI-neutral [dynamic volume assembly
improvement](thermal-main-direct-csr.md) to static heat capacity and
conductivity. It does **not** replace the generic CSR constructor or alter
the public library interface, the solver, the time-step method, or
iteration tolerances.

- Static mass and static volume stiffness are accumulated in ordered sparse
  rows. No element-count-sized input triplet buffers are allocated for
  either volume operator. Empty dynamic placeholders retain their shape.
- Static Robin contributions still follow every volume contribution in the
  combined stiffness, and the separate film operator remains available
  for physical diagnostics. With dynamic conductivity the static film is
  reduced once and copied into the identical preparation placeholder.
- Finite element entries accumulate in the same order as on the control.
  A duplicate-sum overflow is reported at finalization, after the remaining
  input callbacks. The regression forces an actual binary64 duplicate
  overflow and verifies that a subsequent invalid source reports its
  original error instead, with both static and time-dependent conductivity.

## Numerical witness

The continuous temperature on a 1 × 0.5 × 0.25 m box is
`T(x,t) = T_R(t) + s(t) [phi(x) - phi(1)]`, where
`phi' = 1/k_0`, `T_R = 300 - q/10`, and `q = s(t) g_K(t)`.
Here `k_0` jumps by 10,000:1 at the mesh-aligned plane `x = 0.5`;
`C_0` likewise changes from 4000 to 4. The modes are:

| Mode | `g_K` | `g_C` | `s(t)` |
| --- | --- | --- | --- |
| `static` | 1 | 1 | 40 + 20t |
| `static-k` | 1 | 1 + t/4 | 40 + 20t |
| `static-c` | 1 + t/4 | 1 | 50 |

The flux `q` and volumetric source `d(g_C C_0 T)/dt` are affine
in time. Two Crank–Nicolson steps therefore integrate their energy exactly
up to numerical solve error. The test prescribes the analytical field on
the left and gives the right face two equal Robin films: a fixed film
`h=10`, ambient 300 K, and a varying film `h=10+4t`, ambient
`T_R+q/h`. The energy oracle uses the analytical midpoints of the two
materials for storage, then independently checks source, signed boundary
energies, balance, and the unchanged CG stopping criteria.

The isolated preparation witness compares every stored CSR row/column/value
in the two volume operators and the Robin operator, along with the load,
capacity-weight, Jacobian, and initial-state vectors. Its timer and RSS
snapshot end **before** streaming that trace to disk. The public-solve
witness compares all three observed fields and both steps' physical and
linear-solver diagnostics. Candidate and control are compiled with the
same original consumer headers. The separate last-sample fault checks
that even after nearly all static entries have been accumulated, an
invalid source emits no field.

## Reproduce

Build Release archives for the control (`2e8175e`, which already
streams dynamic volume operators) and the current candidate. Then use:

```sh
src=verification/experiments/verify_main_static_stream_3d.cpp
c++ -O3 -DNDEBUG -std=c++20 -I"$CONTROL/include" "$src" \
  "$CONTROL/build/libtoxal_core.a" -o /tmp/toxal-static-control
c++ -O3 -DNDEBUG -std=c++20 -I"$CONTROL/include" "$src" \
  "$CANDIDATE/build/libtoxal_core.a" -o /tmp/toxal-static-candidate
bash verification/experiments/run_main_static_stream.sh \
  /tmp/toxal-static-control /tmp/toxal-static-candidate /tmp/toxal-static-proof
```

The paired runner uses sequential processes and reverses order for the
second largest-case measurement. Peak RSS is for the complete process
at the selected phase. A separate `ulimit -v` constrains virtual
address space, not resident memory. Mesh cells are tetrahedra.

## Verified results on Linux x86-64

All 52 CTest entries passed (471 unit cases). The isolated static
matrices and complete physical/CG traces matched the buffered
control byte for byte in all tested modes and sizes. At 24,576 cells
all three modes matched and independently rejected a last-sample
invalid static source. The wide case rejected it before publishing
a single field at sample 9,437,184.

| Cells and material mode | Phase | Peak RSS, buffered → streamed | Time, buffered → streamed |
| --- | --- | ---: | ---: |
| 786,432, `static` | prepare | 823.1 → 246.0 MiB | 3.86 → 1.57 s |
| 786,432, `static-k` | prepare | 535.1 → 246.1 MiB | 1.57 → 1.18 s |
| 786,432, `static-c` | prepare | 533.9 → 246.0 MiB | 1.48 → 1.38 s |
| 2,359,296, `static` | prepare | 2,515.5 → 739.6 MiB | 9.11 → 4.47 s |
| 786,432, `static` | solve | 822.9 → 759.1 MiB | 8.33 → 6.33 s |
| 786,432, `static-k` | solve | 728.9 → 728.8 MiB | 7.43 → 7.53 s |
| 786,432, `static-c` | solve | 747.1 → 746.5 MiB | 8.21 → 7.21 s |
| 2,359,296, `static` | solve | 2,515.4 → 2,310.6 MiB | 30.54 → 29.73 s |

Largest-case rows are medians of two measurements per executable;
the 786,432-element rows are single observations. The largest
isolated preparation reduced peak RSS by **70.6%** and duration
by **50.9%**. The full largest solve reduced peak RSS by
**8.1%**. Whole-solve times are descriptive, not a
general speed claim; later workspaces still account for most of its peak.
Both builds used
**420** total CG iterations. Maximum field error was
`6.44e-10` K and the maximum signed reaction error
`2.73e-07` J; maximum balance defect was
`2.56e-07` J.

The largest **preparation phase**, not necessarily the full solve,
passed under a **1200 MiB virtual address-space cap**; the control
exited with `std::bad_alloc`. The successful capped run produced
the same 252,290,936-byte operator/load trace
(SHA-256 `349e840866d434b9399156c9d78ca0d835c22355cfffb776143651614a4d6d96`).

[Preparation measurements](thermal-main-static-stream-prepare.csv) ·
[End-to-end solve measurements](thermal-main-static-stream-solve.csv) ·
[Late source rejection](thermal-main-static-stream-fault.csv).

The [direct Dirichlet projection follow-up](thermal-main-dirichlet-projection.md)
removes the triplet staging from the constrained system and measures the
additional reduction in full-solve peak memory.
