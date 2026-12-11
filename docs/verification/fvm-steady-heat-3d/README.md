# Steady heat conduction by 3D Cartesian finite volumes

`toxal::fvm::solve_steady_heat_3d` solves scalar heat conduction on a
uniform Cartesian box of width, height and depth in meters. The number
of cells can differ in each direction. Conductivity and optional
cell-average volumetric generation are supplied in x-fast order.
Boundary callbacks are evaluated once per boundary face center, ordered
x-low/high, y-low/high, z-low/high. Each boundary can set temperature,
outward flux density, or a convective film and ambient temperature.
An unspecified flux callback is insulated; at least one temperature
or positive film anchor is required to make the steady problem nonsingular.

The two half-cell resistances are in series at a material interface.
With face area `A`, perpendicular spacing `h` and adjacent
conductivities `k_a, k_b`, the interior conductance is
`A / ((h/2)/k_a + (h/2)/k_b)`. The film adds `1/h_film` to the
one half-cell resistance. Each interior face contributes one symmetric
coupling, so the anchored discrete operator is symmetric positive
definite in exact arithmetic. It is assembled directly in ascending
seven-point CSR order and solved by the existing true-residual-checked
CG with no preconditioner, Jacobi, or IC(0). For the opt-in Galerkin
V-cycle and comparison against IC(0), see
[3D finite-volume multigrid](../fvm-geometric-multigrid-3d/README.md).

The result returns cell-centered temperatures in kelvin and signed x,
y and z **face rates in watts**, not flux density. Interior faces are
stored once: the same floating-point rate is used with opposite signs
in adjacent cell balances. Domain net outward rate and the maximum
cellwise energy defect are reported independently of the algebraic
CG stopping criterion. At nonconvergence the face arrays are empty;
a partial iterate is not reported as a physically audited solution.
There is no transient, tensor, radiation, nonorthogonal, GPU, MPI, or
commercial-solver claim for this API.

## Independent verification

- An affine field on a 9×7×1 non-cubic box tests prescribed temperature,
  signed outward flux and a convective film together, checks all three
  signed face arrays against `-k grad(T) A`, and verifies callback face
  coordinates and counts. The analytic field matches to `4e-10` K.
- A 5×3×8 box with a 40:1 material jump, planar layer interface and
  convective outlet compares against the independently calculated
  series-resistance temperature and flux, including zero transverse flux.
- A fundamental sine product plus its second z-harmonic changes in all
  axes. The continuum heat source is integrated analytically over
  each cell and compared against the center-point temperature. Total
  generation and outward heat are both `24/pi` W. This avoids a
  right-hand side manufactured by multiplying the implementation matrix.

| Grid | Unknowns | RMS error (K) | Absolute global defect (W) | Max cell defect (W) |
|:---|---:|---:|---:|---:|
| 8³ | 512 | 2.267435e-3 | 4.29e-14 | 3.65e-15 |
| 16³ | 4,096 | 5.676685e-4 | 5.16e-14 | 1.29e-15 |
| 32³ | 32,768 | 1.419683e-4 | 6.81e-16 | 5.44e-16 |

The measured spatial order is approximately two. Negative controls
cover a pure-flux gauge, overflowing dimensions, nonfinite boundary
values, zero conductivity,
invalid films, and a one-iteration linear cap with no emitted face data.

## Reproduce the scale witness

From the repository root after a Release build:

```sh
c++ -O3 -DNDEBUG -std=c++20 -Iinclude \
  verification/experiments/verify_fvm_heat_3d_scale.cpp \
  /path/to/build/libtoxal_core.a -o /tmp/toxal-fvm-heat-3d
taskset -c 8 /tmp/toxal-fvm-heat-3d 64
(ulimit -v 786432; taskset -c 8 /tmp/toxal-fvm-heat-3d 96)
```

## Measured Linux scaling

The layered plate fixture uses 1 and 10 W/(m·K) on either side of a
planar interface and a 4 W/(m²·K) outlet film. The exact through-plane
flux density is 25 W/m² and the transverse flux is zero. One logical
CPU (CPU 8, Xeon Platinum 8573C) was pinned for each independent GCC
14.2 Release run. The API timer includes setup, assembly, IC(0), solve
and heat audits; the RSS is the whole-process peak. There are three
runs per size through 64³, and one separate capped witness at 96³.

| Grid | DOFs | Median API time (s) | CG iterations | Peak RSS (KiB) |
|---:|---:|---:|---:|---:|
| 24³ | 13,824 | 0.0714 | 72 | 5,804 |
| 48³ | 110,592 | 0.9535 | 139 | 29,256 |
| 64³ | 262,144 | 2.2834 | 183 | 67,112 |
| 96³ | 884,736 | 15.2787 | 269 | 222,660 |

The 96³ run used a 768 MiB address-space cap. Its maximum temperature
error was 5.89e-10 K, maximum face flux density error 4.26e-8 W/m²,
absolute global heat defect 2.00e-9 W and maximum cell defect
1.83e-11 W. These are new 3D FVM capacity measurements, not comparisons
with the existing tetrahedral thermal solver or an external product.

A further single 128³ witness under the same 768 MiB virtual cap
solved **2,097,152 cells/DOFs** in **49.355 s**, with 355 IC(0)-PCG
iterations and **525,596 KiB** peak RSS. Maximum errors against the
layered analytical reference were 5.32e-10 K and 4.15e-8 W/m².
The global/local heat defects were 2.31e-9 / 6.94e-12 W. The host,
preconditioner, cap and tolerances are the same as the 96³ witness;
this is not an endurance or speed-comparison result.

```sh
(ulimit -v 786432; taskset -c 8 /tmp/toxal-fvm-heat-3d 128)
```

Linux Release passed 581 unit cases and 18/18 CTest groups, examples
off. Fourteen focused two-dimensional and three-dimensional FVM cases
passed under ASan/UBSan with leak detection disabled. A separate
installed-header and archive consumer passed an analytical 4,096-cell
check. Both prior 2D steady and transient benchmark outputs retained
all printed numerical columns after extracting the common face law.

For time-dependent temperatures with stationary data, see [transient 3D finite-volume heat](../fvm-transient-heat-3d/README.md).
