# Steady Cartesian heat conduction with finite volumes

The C++ API `toxal::fvm::solve_steady_heat_2d` uses one cell-centered
unknown per orthogonal rectangular control volume. The rectangle is
extruded with a constant depth to define physical face areas and volumes.
Material conductivity is a positive scalar per cell; optional signed
source densities are control-volume averages. A boundary face can impose
temperature, outward flux density, or convection to an external
temperature. Insulation is the zero-flux default. At least one temperature
or convection boundary is required; all-flux singular cases are rejected.

An interior face integrates heat rate with two half-cell resistances in
series: `G = area / (dx/(2*k_left) + dx/(2*k_right))` for an x-face.
For a convection boundary, use `G = area/(dx/(2*k_cell) + 1/h)`. The
same conductance is applied to adjacent cells with opposite signs,
yielding symmetric sparse equations. Right/top minus left/bottom is
positive net outward heat. The result exposes oriented watt rates
for all faces and both the integrated balance and worst individual cell
defect, but only when the existing true-residual CG solver converges.
On an iteration cap the CG result remains inspectable, without a
converged heat audit. This is a diffusion model for orthogonal scalar
materials, not anisotropy, nonorthogonal geometry, flow, radiation, or a
transient model.

## Independent verification

- **Layered film wall:** a 1 m pair of half-width materials at 1 and
  10 W/(m K), a prescribed 310 K left face, ambient 290 K, and right
  film coefficient 4 W/(m² K). Series resistance gives exactly 25 W/m².
  Unit tests compare every cell temperature and every x-face heat rate.
- **Mixed sine field:** on the unit square, exact cell-average source
  for `T=sin(πx)sin(πy)+0.5sin(πx)sin(2πy)`; prescribed zero boundary
  data, conductivity 1, 0.2 m depth. The exact total generated heat
  is 1.6 W. The manufactured errors below compare cell centers.
- **Additional controls:** outward flux sign against a linear profile,
  a one-cell two-axis thermal balance, invalid material/film and
  unanchored geometry, and forced nonconvergence without returned flux.

| Cells | RMS center temperature error (K) | Absolute global defect (W) |
|---:|---:|---:|
| 256 | 7.23212155e-4 | 2.66e-14 |
| 1,024 | 1.80739508e-4 | 4.93e-15 |
| 4,096 | 4.51808224e-5 | 2.20e-14 |

Measured convergence order is approximately 2.00 on these uniform grids.
Cell defects are below 2.28e-15 W for this case. This does not establish
an order for discontinuous coefficients or arbitrary source data.

## Measured layered-wall scaling

Linux GCC 14.2 Release on one pinned logical CPU of an Intel Xeon Platinum
8573C, three fresh processes per grid. The median function time covers
conductance setup, sparse assembly, CG/IC(0) and face audit, excluding
benchmark setup and the independent checks. Peak RSS is the median of
whole-process high-water readings (Linux wait4).

| Cells / DOFs | Median function time (s) | CG iterations | Peak RSS (KiB) | Max temperature error (K) |
|---:|---:|---:|---:|---:|
| 4,096 | 0.0161 | 121 | 9,088 | 7.24e-11 |
| 16,384 | 0.1475 | 237 | 9,088 | 2.16e-10 |
| 65,536 | 1.0571 | 464 | 20,488 | 4.96e-10 |
| 147,456 | 3.4555 | 675 | 44,168 | 7.49e-10 |

For the largest grid, every x-face flux density was within 3.33e-8
W/m² of 25 W/m²; max individual cell balance defect was 8.70e-11 W.
Repeat accuracy traces were identical to the shown precision. This
is a single-thread scaling measurement, not evidence of linear time,
production readiness, or a performance comparison with FEM.

Build the Linux Release static core and run the witness:

```bash
c++ -O3 -DNDEBUG -std=c++20 -Iinclude \
  verification/experiments/verify_fvm_heat_scale.cpp \
  /path/to/build/libtoxal_core.a -o /tmp/toxal-fvm-heat
for trial in 1 2 3; do
  for n in 64 128 256 384; do taskset -c 0 /tmp/toxal-fvm-heat "$n"; done
done
```

Linux Release passed 569 unit cases and all 18 configured CTest groups
(examples off). Four focused ASan+UBSan cases passed with instrumentation
on the finite-volume implementation and its tests (leak checks off). A
separately installed header and static-library consumer also passed.
Native Windows, MPI/GPU, transient FVM and meshes beyond this benchmark
were not tested.

For the optional PCG V-cycle and paired IC(0) measurements, see
[Cartesian finite-volume geometric multigrid](../fvm-geometric-multigrid/README.md).

For orthogonal boxes, see [steady finite-volume heat in 3D](../fvm-steady-heat-3d/README.md).
