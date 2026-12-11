# Choose the Cartesian heat V-cycle row layout once per level

The 3D finest level uses compact symmetric rows; the coarser levels and
2D grids use full stencils. Move that layout selection outside the hot
Gauss–Seidel, residual, restriction and transpose-sweep loops. The compact
upper face still comes from its neighbor's lower coefficient; crossing an
axis boundary lands on a stored zero, and a bound protects the last rows.
The coarse Galerkin construction, coefficient storage, arithmetic order,
solver stopping rules, and public APIs are unchanged.

## Reproduction

Use comparable Release builds of the revision before this change and of
the candidate. Compile the **candidate copy** of
`verification/experiments/verify_fvm_layered_orthotropic_heat_3d.cpp`
against each build's static core to provide identical benchmark code and
the optional `--fingerprint` flag. Link the executables as `./before`
and `./after` in an otherwise empty working directory. On Linux run
`taskset -c 8 python3 <checkout>/verification/experiments/compare_fvm_multigrid_dispatch.py`
(substitute an available logical CPU). The harness alternates order,
caps each address space at 512 MiB, records solve times and process peak
RSS, and compares healthy output with the time column removed. It checks
capped and IC(0) controls separately. The fingerprint covers every
temperature and signed face-rate value, compared on this host only; the
independent analytic checks still run and are not replaced by the digest.

Use `--frontier` for four alternating pairs at 96³.

## Measured Linux Release results

GNU C++ 14.2, Xeon Platinum 8573C pinned to CPU8; same fixture and matching
objects, 512 MiB virtual cap. Times include the steady solve API's setup,
not the fixture's independent audit. “Paired decrease” is one minus the
median of the after/before time ratios, not the ratio of the time medians.

| Cells | Pairs | Before median (s) | After median (s) | Paired decrease | Faster pairs |
|---:|---:|---:|---:|---:|---:|
| 110,592 | 6 | 0.52225 | 0.51235 | 2.24% | 4/6 |
| 373,248 | 4 | 2.11782 | 2.11074 | 0.24% | 2/4 |
| 884,736 | 4 | 7.08494 | 6.01649 | 15.02% | 4/4 |

Only the largest case showed a substantial, consistent improvement in
this sample. Peak RSS stayed around 222 MiB for the largest case. Iteration
counts, printed diagnostics and cell/face fingerprints matched throughout.
No general speedup, native Windows result, or endurance result is implied.
