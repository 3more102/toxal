# Geometric multigrid for 3D finite-volume heat

Set `SteadyHeat3DProblem::geometric_multigrid = true` and leave the
standard CG preconditioner set to `None`. The default remains unchanged.
This uses true-residual-checked PCG with a fixed symmetric V-cycle, not
a change to the fine equations, heat source, or conservation audit.

The 2D and 3D kernels share the same dimension-parameterized operator:
group up to two cells in each direction, restrict by summing residuals,
form `P^T A P`, prolongate a constant correction within each aggregate,
and apply forward and transpose backward Gauss–Seidel sweeps. Each fine
edge either contributes to the coarse diagonal or retains its coordinate
direction. This preserves the seven-point stencil and all existing
boundary anchors without another material model. A single coarse cell
is solved directly. Odd grid axes and one-cell-thick axes are allowed.
The positive, symmetric action follows the
[existing V-cycle argument](../fvm-geometric-multigrid/README.md).

Validation includes the 40:1 layered material case on an odd rectangle,
the nonseparable manufactured sine with second-order convergence on
8³, 16³ and 32³ cells, and a direct V-cycle test for positivity,
symmetry, additivity and repeatability on a heterogeneous 7×5×9 grid.
A bare iteration cap emits no heat rates. Conflicting IC(0)/Jacobi
options are rejected. On 128² and 384² cells, all printed pre-existing
2D steady and transient MG numerical results match exactly.

This is steady, serial, scalar heat on a uniform orthogonal grid. It is
not used for arbitrary CSR matrices or tetrahedral FEM. The same
hierarchy can now be reused in the [3D transient FVM solver](../fvm-transient-heat-3d/README.md); timings in this note are steady. Piecewise-constant interpolation is not expected to give
mesh-independent iteration counts. Extreme anisotropy, MPI, GPU, native
Windows, endurance and vendor comparison were not measured.

## Reproduce

Build the scale experiment against a Release archive as in the
[3D steady heat instructions](../fvm-steady-heat-3d/README.md).
Use the same executable and cap for both settings:

```sh
(ulimit -v 786432; taskset -c 8 /tmp/toxal-fvm-heat-3d 96)
(ulimit -v 786432; taskset -c 8 /tmp/toxal-fvm-heat-3d 96 mg)
```

An intentional build without the transpose post-sweep failed the
adjoint-product test (0.519356 vs 0.478209) and failed convergence
of the manufactured field. The ordinary build retains the transpose
sweep and passes these gates.

## Matched measurements

One pinned logical CPU (CPU 8, Linux x86-64, Intel Xeon Platinum 8573C,
GCC 14.2 Release), identical layered plate, 768 MiB virtual-address cap,
and identical tolerances in both modes. Matched fresh-process pairs use
alternating run order; 128³ is only one pair. API time includes geometry,
CSR assembly, preconditioning setup, CG and physical heat audits. Peak
RSS is the whole-process maximum, reported separately from the virtual
cap. These are internal preconditioner comparisons, not comparisons to
the 3D FEM path or a vendor product.

| Grid | DOFs | Pairs | IC(0) / MG median (s) | Median paired reduction | CG iterations | Peak RSS IC(0) / MG (KiB) |
|---:|---:|---:|---:|---:|---:|---:|
| 64³ | 262,144 | 4 | 3.065 / 1.150 | 62.5% | 183 / 47 | 67,112 / 70,508 |
| 96³ | 884,736 | 3 | 15.087 / 4.720 | 68.2% | 269 / 56 | 222,664 / 234,204 |
| 128³ | 2,097,152 | 1 | 45.551 / 16.771 | 63.2% | 355 / 65 | 525,600 / 552,740 |

On 2,097,152 cells, the MG witness had 3.66e-10 K maximum error
against the analytical temperature, 9.71e-9 W/m² maximum flux-density
error, and 1.90e-10 / 1.92e-12 W absolute global/local heat defects.
The rise in peak RSS is about 5.2%, a tradeoff for the observed
reduction in iterations and wall time. Both versions passed the same cap
and tolerances. This single pair is evidence of an achievable run,
not a replicated speed estimate at this size.

The Linux Release suite passed 582 unit cases and all 18 CTest groups.
Fifteen focused FVM cases passed under ASan+UBSan with leak detection
off. An installed-header/archive consumer passed a 4,096-cell
analytical MG smoke test.
