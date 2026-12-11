# Conservative non-mesh-aligned P1 volume source

For a stationary, element-local source with a planar onset, set
`TransientHeat3DProblem::cell_positive_affine_source`. Each row has four
**signed** source values in the exact order of the element's connectivity,
in W/m³. For a planar ramp `max(g(x), 0)` pass the affine function `g`
at the vertices, not the already clipped values. The positive part of its
interpolation is integrated as an additive source alongside static spatial,
constant cell and time-varying callbacks. Empty leaves the legacy path selected.
This C++ API feature does not modify the mesh, material quadrature, time
sampling or boundary conditions. The same source must be supplied if a caller
reconstructs the problem on restart. No project-file serialization is added.

The active polyhedron is decomposed into one or three subtetrahedra.
Both interpolation weights of each crossing are calculated directly, instead
of using a rounded complement. Positive relative subvolumes are products of
these edge fractions, avoiding the cancellation of whole-minus-inactive
integration on a small sliver. The original P1 test functions are transferred
to the subvertices. The volume times
`(sum(q)*sum(phi) + dot(q, phi))/20` is the exact affine product integral on
a subtetrahedron. The final sum includes the physical Jacobian of the parent.
There are no sampled source callbacks or tolerance-based snapping in this path.

## Independent verification

For each original P1 component, tests compare the actual implicit heat solve
with independently derived exact nodal loads. On the reference tetrahedron,
the integral of the square of the positive part of a barycentric affine
field is the third divided difference of `max(x,0)^5/60` at the four signed
vertex values. This follows by repeated integration of the fundamental
theorem of calculus over the simplex. Half its derivative with respect to a
vertex value is the corresponding nodal load. The tests use rational values
from that expression (using continuous limits for equal inactive knots).
They exercise 0–4 active vertices, strict and exact-zero cuts, all 24 vertex
permutations, and a scaled/translated physical tetrahedron with Jacobian 8.
A two-tetrahedron, insulated check demonstrates that cell-local input on
one side of a shared face does not create source on the other.

For the former unresolved reference ramp `max(x−3/4,0)` on a unit
reference tetrahedron, both four- and eight-point callbacks see zero.
The clipped path matches the independent energy `dt*(1/4)^4/24`
and the independent nodal temperature; this is tested through dynamic
conductivity and additive cell and time-dependent sources.

## Scale fixture and logs

The separate insulated unit-box probe makes six tetrahedra per cube and
advances one backward-Euler step with unit conductivity and capacity.
The source ramps from the fixed plane `x=0.731`. The analytic source energy
is `dt*(1−0.731)^2/2`, independent of how the plane cuts the discretization.
This checks the global source integral and heat content. It is not a
continuum temperature benchmark or an endurance test.

After a Release build (static library) from the repository root:

```sh
g++ -std=c++20 -O3 -I include \
    docs/verification/thermal-m2-clipped-source/cut_source_probe.cpp \
    build/libtoxal_core.a -o build/cut_source_probe
python3 docs/verification/thermal-m2-clipped-source/collect_linux.py \
    ./build/cut_source_probe 8 build/cut-source
```

The collector reverses the mode order on the second repetition, pins one
Linux CPU, applies a 768 MiB virtual-memory ceiling, records whole-process
wall/RSS, and compares scientific output exactly across repetitions. Replace
8 with an available CPU if required. Runtime and RSS include mesh assembly,
the input field, solver and process startup, not just volume integration.

**Limitations.** One stationary affine ramp per element, not a general
piecewise source or nonlinear interface reconstruction. Input adds up to
32 bytes per tetrahedron on ordinary 64-bit implementations. Extreme
subnormal intermediate ratios, native Windows, and commercial solvers
were not qualified here.

## Measured result

GCC 14.2 Release Linux, Intel Xeon Platinum 8573C, one CPU, two repeats per
mode/grid; scientific CSV was byte-identical between repeats.

| Tetrahedra | Four-point source error (J) | Eight-point source error (J) | Clipped source error (J) |
|---:|---:|---:|---:|
| 162 | 1.710e-5 | 1.864e-6 | 0 at double precision |
| 10,368 | 7.685e-7 | 2.554e-8 | 0 at double precision |
| 82,944 | 4.811e-7 | 2.669e-7 | 0 at double precision |
| 663,552 | 5.252e-8 | 1.578e-9 | 0 at double precision |

At the largest grid (117,649 nodes), the clipped run's heat content was
within 2.71e-15 J of the analytic input. Clipped whole-process wall times
were 2.070–2.364 s and peak RSS was 163,424 KiB, versus 1.996–2.104 s and
142,688–142,704 KiB for the four-point path. The approximately 20 MiB RSS
increase is consistent with the separately supplied vertex values (32 bytes
per cell). The run ranges overlap; this is a limited accuracy/resource
comparison, not evidence of a speedup or a general performance regression.
Raw `linux-science.csv` and `linux-timings.csv` preserve all samples.

All 654 Release Linux unit tests and 103 CTest groups passed. The default
legacy 3,072-tetrahedron and off-grid 162-tetrahedron scientific outputs are
byte-identical to the matched v135 defaults.

A [dedicated range audit](portable-range/README.md) covers cut weights
that disappear under binary64 intermediates even though the final loads
are representable.
