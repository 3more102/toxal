# Verified nonlinear electrothermal continuation

The stationary 3D two-way Picard solver accepts an optional
`initial_nodal_temperature_kelvin` vector in the shared mesh order. An
empty vector preserves the original uniform initialization. A nonempty guess
overrides the scalar and must match the number of nodes, with finite values
strictly above zero kelvin. It is copied into the solve, not mutated. The
prescribed temperatures and convergence checks are unchanged. On convergence
or the iteration limit, ownership of the temperature iterate used for the
last material evaluation is transferred to the result instead of copying it
on every iteration. A warm start is not a transient initial state, a guarantee
of convergence, or a branch-tracking algorithm.

## Independent continuum check

In a unit cube with both transverse directions insulated, use one-dimensional
voltage drop V=0 to V=10 V and T=300 K at both x faces. Electrical and thermal
conductivities share the temperature factor
`s(T)=1+0.06*(T-300)`, with reference values 2 S/m and 4 W/(m K). No external
volumetric heat or electrical source is applied; Joule heating closes the
feedback loop. For voltage increasing with x, let `J=σ(T)*dV/dx` be the
positive current magnitude. The heat equation gives
`d(-k(T)*dT/dx)/dx = J*dV/dx`. Dividing by the voltage gradient and
using the common temperature factor yields

```text
T(V) = 300 + (σ0/(2*k0))*V*(10 - V)
F(V) = V + 0.06*(σ0/(2*k0))*V^2*(10/2 - V/3)
x(V) = F(V)/F(10)
J = σ0*F(10) = 25 A/m^2
P = 250 W, with 250 W total outward heat at steady state
```

The test inverts the monotone cubic by bisection at every mesh node,
compares both solved fields against the reference, and checks integrated
electrical power and thermal reaction. These are maximum nodal errors,
not spatial L2 errors or general orders of convergence.

| Tetrahedra | Free nodes per field | Max voltage error (V) | Max temperature error (K) | Total power error (W) |
|---:|---:|---:|---:|---:|
| 384 | 75 | 0.07773466 | 0.19820864 | 2.912407 |
| 3,072 | 567 | 0.02080121 | 0.07037376 | 0.706531 |
| 24,576 | 4,335 | 0.00550534 | 0.01927732 | 0.174966 |

The worst measured signed energy-balance defect in magnitude was
9.10e-12 W. On the middle grid, a converged 9.9 V field used at 10 V
reduced iterations from 19 to 16. The two results agree within 5e-8 K
and 1e-6 W; the same unrelaxed 1e-8 K fixed-point gate applies to both.
Separate tests verify explicit uniform initialization, invalid guesses, and
preserved final-iterate semantics at the iteration cap. This check
does not validate nonmatching meshes, transient feedback, or thermal runaway.

## Timed warm-versus-cold sweep step

With a Release static build and a permitted logical CPU (CPU 0 below):

```bash
c++ -O3 -DNDEBUG -std=c++20 -Iinclude \
  verification/experiments/benchmark_electrothermal_warm_start.cpp \
  /path/to/build/libtoxal_core.a -o /tmp/toxal-electrothermal-sweep
taskset -c 0 /tmp/toxal-electrothermal-sweep > sweep.csv
```

Six paired samples alternate order on the same CPU. The measured target
solves use a 12×12×12 structured grid with 10,368 tetrahedra and 1,859
free nodes per field. The neighboring field is already available, as it
would be in a continuation sweep; its computation is not included in either
target solve time. This is not a comparison of total first-time solve cost.

On Linux/GCC 14.2 Release (Xeon Platinum 8573C, logical CPU 0), cold/warm
wall medians were 1.029/0.766 s; the median of the
six paired reductions was 17.1% (range
10.7%–29.3%). Warm won all six pairs, with
19→16 iterations in every sample. The largest warm/cold differences
were 3.405e-11 K and 7.555e-9 W. Peak RSS was 18,200 KiB for the combined
benchmark process, not separate cold/warm RSS. The six rows, with order
and times, are in `paired-12-grid.csv`.

Linux Release passed 560 unit cases and all 18 configured CTest groups
(examples disabled). All 16 cases in this translation unit passed with
ASan/UBSan instrumentation on the nonlinear solver and test sources only;
leak checking was disabled. Windows was not run.
