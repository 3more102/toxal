# Main-based candidate for streamed dynamic thermal assembly

This local candidate is based on upstream main and the separate
static-mass symmetry repair. It brings over only two pieces of the
previous experimental memory work:

1. Push dynamic material cell contributions directly into ordered
   sparse row bins, avoiding two volume-sized triplet buffers.
2. Do not reserve static volume buffers for dynamic operators.
   Budget for the static Robin film entries is unchanged.

It keeps the stock solver, physical state representation, time-step
logic, checkpoint format, and generic triplet constructor. There are
no diagnostics or runtime environment switches in the candidate.
The CSR class has the same data members and layout; the row builder
is an internal friend so it can move its validated canonical arrays
into the existing object. No immutable shared storage, optional
cache eviction, or encoded-reference prototype is part of this port.

Each row receives the same additions in the same element/quadrature
order and promotes its staging to an ordered map after 24 distinct
columns. Duplicate overflow fails at finalization, before publishing
any computed state, as it does for the previous triplet route after
callbacks finish. Tests explicitly cover a promoted row with
order-dependent cancellation and delayed overflow.

## Reproduce

Build both this branch and the main-based static-mass prerequisite
in Release. Compile
`verification/experiments/verify_main_dynamic_stream_3d.cpp`
against each library and run each executable with a fresh trace path.
The public-C++ test uses 786,432 tetrahedra, two CN steps, a 1e4:1
conductivity ratio, time-dependent conductivity/capacity and
Dirichlet/Robin faces. It checks a manufactured field, stored energy
and the trapezoidal reaction. The trace contains all observed fields,
physical ledger values and solver diagnostics. Compare traces with
`cmp`; Linux RSS counts the complete process, not just matrix bytes.

## Verified main-based results

All 52 CTest entries passed, including 470 unit cases. In four
fresh public-C++ processes (two per build), the same 786,432-cell
dynamic solve used 309 iterations and produced byte-identical
fields and ledgers. The streamed executable in this comparison was
compiled with the pre-change headers and linked against the candidate
archive. Maximum field and reaction errors were 1.75e-9 K and
1.37e-7 J, with no solver tolerance changes.

| Dynamic assembly | Median peak RSS | Median solver duration |
| --- | ---: | ---: |
| Buffered main-based control | 1,123.8 MiB | 10.66 s |
| Streamed candidate | 716.1 MiB | 8.70 s |

This is a **36.3%** peak reduction and **18.4%** shorter solve on this
fixture. Under a separate 840 MiB virtual address-space limit
(`ulimit -v 860160`), the control exited with `std::bad_alloc`;
the streamed solver passed again with the identical trace.
The high-contrast encoded 1e10:1 study is separate. This validates
the main-based stock absolute solver at 1e4:1 on Linux only.
[Raw measurements](thermal-main-direct-csr.csv).

A separate [mixed-film scale witness](thermal-main-mixed-film-scale.md)
tests the same implementation up to 2,359,296 tetrahedra.

The [static-volume follow-up](thermal-main-static-stream.md) extends
the same row reducer to initial preparation and measures that phase
separately from the full transient solve.
