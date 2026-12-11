# Lower-memory thermal step endpoints

The local candidate builds on the direct Dirichlet projection
(`113ad4d`). It leaves the public CSR layout, solver API, operator
arithmetic, and iteration tolerances unchanged.

1. When a property is static, a step borrows the matrix from the
   immutable prepared problem rather than cloning it at both
   endpoints. Static capacity weights are borrowed as well. Any
   callback-dependent material is still constructed at each required
   endpoint and owned by that step state.
2. A cache key owns one matrix for equal previous/next endpoints,
   otherwise each distinct present endpoint has its own exact CSR
   snapshot. A present but empty matrix does not match an absent
   endpoint, and previous/next order matters. No hashes or tolerances
   are used for matrix identity.
3. On a cache miss, obsolete operators and keys are released before
   replacements are built. The step operator slot stays empty until
   all required keys are available. The separate CG cache continues
   to verify exact system identity itself before reusing a factor.

New tests cover distinct binary64 keys, mutation of the original
matrix after caching, one-sided and absent endpoints, and a forced
step-matrix overflow followed by a successful reuse of the cache slot.
The overflow case publishes only the initial field, leaves no completed
operator for the failed step, and does not increment its build counter.
Existing tests cover reuse for ambient-only changes and rebuilds for
time-dependent conductivities and capacities.

## Reproduction

Build previous (`113ad4d`) and candidate Release archives. Compile
both consumers with the previous public headers. The runner executes
the established 2,359,296-tetrahedron witnesses in both launch orders,
checks per-step fields, physical energy and CG diagnostics exactly,
and verifies rejection on the final invalid conductivity sample. It
also compares both mixed-material modes on 24,576 tetrahedra.

```sh
TOXAL_STATIC_CAP_MIB=1450 TOXAL_DYNAMIC_CAP_MIB=1700 \
  verification/experiments/run_main_thermal_endpoint_cache.sh \
    "$PREVIOUS" "$CANDIDATE" /tmp/thermal-endpoint-evidence
```

A value of zero for either cap skips that extra virtual-address-space
test. Peak RSS and the independently imposed address-space cap are
different measurements.

## Verified results

Linux x86-64, GCC 14.2. All 52 CTest entries passed (475 unit cases).
The 2,359,296-cell results below are medians of two sequential trials
per executable, with launch order reversed on the second trial.

| Materials | Peak RSS, previous → candidate | Reduction | Solve time, previous → candidate | Max field error | Max signed reaction error |
| --- | ---: | ---: | ---: | ---: | ---: |
| static | 1,742.1 → 1,177.2 MiB | 32.4% | 22.75 → 21.95 s | 6.44e-10 K | 2.73e-07 J |
| dynamic | 1,720.7 → 1,510.7 MiB | 12.2% | 24.40 → 24.39 s | 7.64e-10 K | 2.83e-07 J |

All four traces matched byte for byte within each material case.
Both used 420 total IC(0)-preconditioned CG iterations. No broad
timing claim follows from two trials.

The negative conductivity injection failed on sample 9,437,184.
Both rejected the endpoint and kept the same 6,606,912-byte prefix
(SHA-256 `4f7fe6b44bffab8c3b086a6def00f297594b73f8974e67b7e960237d47119631`).

The dynamic candidate completed with an identical trace under **1700 MiB**
of virtual address space; the previous solver threw `std::bad_alloc`
after writing 6,606,912 trace bytes. This limit is not peak RSS.

The static candidate completed with an identical trace under **1450 MiB**
of virtual address space; the previous solver threw `std::bad_alloc`
after writing 3,303,456 trace bytes. This limit is not peak RSS.

[Raw numerical measurements](thermal-main-endpoint-cache.csv) ·
[Endpoint rejection](thermal-main-endpoint-cache-fault.csv).

The two mixed-material solves also matched at 24,576 cells.
[One varying material](thermal-main-endpoint-cache-mixed.csv).

After updating the existing internal diagnostic for the new cache
layout, the previous and candidate adaptive verifier summaries
matched exactly: 53 accepted and seven rejected trials at 24,576
cells, with a maximum heat-balance residual of 1.021e-12 J.
The separate fixed-step near-cancellation oracle also matched the
previous output exactly. Use `verify_static_thermal_mass_symmetry.cpp`
from the corresponding checkout for each internal-layout witness.

The [4.72-million-cell follow-up](thermal-main-4m-scale.md) doubles
the operational scale and measures virtual as well as resident peaks.
