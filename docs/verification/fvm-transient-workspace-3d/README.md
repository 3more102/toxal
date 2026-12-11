# 3D Cartesian transient heat workspace reduction

The accepted temperature field and the candidate must coexist until
the energy gate passes. The old implementation held a separate candidate
vector in addition to the conjugate-gradient increment. The increment is
already privately owned by the step, so its storage now becomes the
candidate field in place. It is swapped into the accepted result only
after convergence and the existing energy check. Rejected or non-finite
trials cannot modify the last accepted state.

When no volumetric source is configured, the existing model defines a
positive zero for every cell. The same value is supplied without
allocating a dense source vector. Configured fields still use the same
precomputed conversion and long-double totals. With no source the change
removes **16 bytes per cell** of concurrent step storage, or **32 MiB**
at 128³; cases with explicit generation remove 8 bytes per cell. No
change is made to the heat-capacity storage, assembled CSR, solver
convergence, multigrid, time integration, or energy acceptance criteria.

The verification uses:
- A mixed-wall case proving that absent and explicit zero sources have
  identical temperatures and energy rows under IC(0) and multigrid.
- Existing nonzero-source, atomic second-half energy rejection, and
  linear nonconvergence controls.
- The independent insulating mode and retained temperature/ledger
  fingerprint over paired baseline and candidate CMake Release builds.
- Adaptive uncached and 2-slot cached controls with numerical columns
  compared against the original build.

## Measured results

Linux x86-64, GCC 14.2 Release, one pinned logical CPU, two alternating
pairs per size; 1,024 MiB virtual address-space cap for the paired tests.
The wall clock covers the solve API, not setup of the benchmark.
Peak resident memory uses Linux `wait4`.

| Grid | Base median s | Candidate median s | Base median RSS KiB | Candidate median RSS KiB | RSS change |
| --- | ---: | ---: | ---: | ---: | ---: |
| 96³ | 10.968 | 11.009 | 289,888 | 276,062 | -4.77% |
| 128³ | 32.002 | 32.449 | 684,366 | 651,600 | -4.79% |

Both complete CMake Release builds were also tried at a **660 MiB** virtual
cap. The baseline failed with `std::bad_alloc`; the candidate completed
**8 steps on 2,097,152 cells in 35.485 s** and peaked at
**651,596 KiB RSS**. All numerical columns and same-host
temperature/ledger fingerprints matched the uncapped comparisons. Error
against the exact time-discrete solution was 1.705e-13 K; the
maximum domain/cell energy defects were 2.712e-16/1.304e-17 J.
No mesh-independent runtime claim is made.

Release: **592 unit tests and all 18 CTest groups passed**. **15 focused
ASan/UBSan** cases passed with the changed solver code instrumented (no
leak checking). The installed 4,096-cell, eight-step fixture retained
its fingerprint. This result is a structured thermal FVM memory
improvement, not a FEM, vendor, endurance, GPU, MPI or Windows result.
