# Nodal storage for conservative affine heat sources

For a continuous P1 signed source field, use
`TransientHeat3DProblem::nodal_positive_affine_source`, one value in W/m³
per mesh node, in global mesh-node order. The solver gathers four values
per tetrahedron and uses the same positive-part integration and local
load accumulation as `cell_positive_affine_source`. Do not pass both
representations. Empty means absent; wrong length and nonfinite inputs
are rejected. Discontinuous element-local values still require the cell
representation. Neither vector should contain values clipped in advance:
the integrator itself clips the signed interpolant.

The optional nodal representation stores 8 bytes per vertex instead of
32 bytes per element for doubles on the measured platform. No duplicate
cell vector is constructed. The new format affects neither the matrix
nor any physics/quadrature settings; assembly order is unchanged. To
restart from a checkpoint, supply the same signed source values when
reconstructing the problem. No project-file format is added.

## Independent oblique-cut control

The unit cube is insulated with unit conductivity and capacity, starting
with zero temperature rise. A single backward-Euler step uses the source
`max(x+y+z-2.729,0)`. The active corner is a simplex of depth
`h=3-2.729`. The analytic deposited energy is `dt*h^4/24`, from
integrating the linear ramp over that simplex in continuous coordinates,
with no dependence on how the plane intersects the mesh. The harness
requires agreement with both the analytic total and the independent heat
content. It also compares every emitted temperature byte and the printed
ledger values between the two representations and fresh
processes at each size, then records the field fingerprint. This test is
not a claim of local continuum accuracy on a finite mesh.

Unit tests compare the two forms through the actual integration entry
point on two connected, skew cells with different connectivity ordering,
static and dynamic conductivity, three time steps, and both BE and CN.
They also check rejection for incompatible, nonfinite and short inputs,
and that an inactive source contributes exactly zero.

## Reproduce

After building the Release static library, run from the repository root:

```sh
g++ -std=c++20 -O3 -I include \
  docs/verification/thermal-m2-nodal-clipped-source/nodal_source_probe.cpp \
  build/libtoxal_core.a -o build/nodal_source_probe
python3 docs/verification/thermal-m2-nodal-clipped-source/collect_linux.py \
  ./build/nodal_source_probe 8 build/nodal-cut
```

Replace 8 with an allowed CPU on the target Linux system. The collector
uses a 768 MiB address-space limit, reverses mode order on alternating
pairs, measures child peak RSS with `wait4`, and deletes raw fields after
byte comparisons. Wall time includes input creation, mesh assembly, startup
and raw field output; it is not a solver-only speed metric.

## Measured results

GCC 14.2 Linux Release, Xeon Platinum 8573C, one CPU, virtual cap 768 MiB.
All fields and compared ledger values reproduced exactly. The largest
case (1,572,864 tetrahedra, 274,625 nodes) used 50,331,648 vs 2,197,000 bytes
of source payload, and the largest peak RSS across four matched runs
was 380,084 vs 333,052 KiB (12.4% lower for nodal storage). Median full
process wall time was 5.869 vs 5.547 s, but this measures the entire workflow
on this fixture, not the inner linear solve. All input modes used 320
linear iterations at that size. The deposited source equaled the analytic
7.022891251302074e-6 J at reported precision; independently integrated
heat content differed by 6.99e-15 J. The 82,944- and 663,552-element
results and all run samples are in the companion CSVs.

All 656 Linux Release unit tests and 103 CTest groups passed. Two prior
default-path scientific outputs remain byte-identical to v136. This was
a one-step stress comparison, not a soak or native Windows/vendor result.
