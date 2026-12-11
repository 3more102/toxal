# Compact finest-level stencil for 3D Cartesian heat multigrid

The 3D finite-volume heat discretization constructs a symmetric operator: a
face conductance is shared by the two cells it connects. The finest level of
the geometric multigrid preconditioner now stores each diagonal and only the
three negative-direction coefficients per cell. The corresponding
positive-direction coefficient is read from the neighbor. A row crossing a
grid line encounters a zero negative face; a separate bound prevents reading
past the linear buffer. Dimensions of extent one and omitted zero edges remain
supported. Construction checks exact agreement of nonzero transpose edges
before using the compact representation.

This replaces seven with four binary64 values per finest-grid cell (24 bytes
saved per cell; **48 MiB** at 128³). Coarse levels retain both directions and
are constructed with the same long-double Galerkin accumulation order, so
the change does not require separately rounded coarse entries to compare
equal. The original CSR operator, true residual, solver tolerance, restriction,
prolongation, forward and transpose sweeps, and public APIs are unchanged.

The new unit control tests missing and unequal transpose contributions on a
grid with collapsed axes. The existing odd-box inverse-action tests check
positivity, symmetry, linearity, and repeatability. The eight-step insulated
3D transient fixture verifies against the exact **time-discrete** eigenmode
and checks energy conservation. Its optional `--fingerprint` emits a
same-host diagnostic over every final temperature and ledger entry; it is not
a portable golden value or a substitute for numerical checks.

## Reproduction

Build both revisions in Release with the same compiler/configuration. Link
`verification/experiments/verify_fvm_transient_3d_scale.cpp` from the optimized
revision against each build's `libtoxal_core.a`. On Linux, pin both programs
to the same logical CPU, and repeat `./benchmark 96 --fingerprint` and
`./benchmark 128 --fingerprint` in alternating order. Record solver time and
child peak RSS. Virtual address-space caps, where reported, use RLIMIT_AS
and are not RSS caps. This fixture covers serial scalar structured 3D thermal
FVM, not unstructured FEM, GPUs, MPI, or endurance.

## Measured results

Linux x86-64, Intel Xeon Platinum 8573C, GCC 14.2 Release, pinned to a single
logical CPU. The repeated developmental comparisons below use the same
unmodified Release archive except for relinking the two updated FVM translation
units into the candidate (same optimization and language version; candidate
pilot objects did not request PIC). Timings include the solve API, including
setup, but not the fixture's own verification. Two runs per variant with
alternated order for each size, at a 1024 MiB virtual address-space limit:

| Grid | Base median s | Compact median s | Base median RSS KiB | Compact median RSS KiB | RSS change |
| --- | ---: | ---: | ---: | ---: | ---: |
| 96³ | 17.539 | 15.643 | 310,630 | 289,892 | -6.68% |
| 128³ | 36.178 | 34.473 | 733,506 | 684,354 | -6.70% |

All non-timing numerical output and fingerprints matched between paired
transient runs. At a **705 MiB** virtual cap using the two complete CMake
Release builds, the baseline failed with `std::bad_alloc` and the compact
candidate accepted all **8 steps at 2,097,152 cells**: 34.103 s,
684,360 KiB peak RSS, 232 total PCG iterations, maximum
time-discrete temperature error 1.705e-13 K, global/local energy
defects 2.712e-16/1.304e-17 J. Separate 2D transient and
3D steady controls for both preconditioners had identical reported numerical
columns. **587 unit tests and all 18 Release CTest groups passed**; 20 focused
tests passed with changed code instrumented using ASan/UBSan (leak checking
disabled). The installed header/library passed the 4,096-cell transient
fixture. The measured memory change is fixture-specific.
