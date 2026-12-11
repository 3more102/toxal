# Cubic-time heat verification without spatial truncation

In an insulated unit cube use constant volumetric capacity 1 and isotropic
conductivity 0.05, with uniform initial temperature 2 K. The volumetric source
is q(t)=3t² for 0≤t≤1 second. Exact temperature throughout the cube is 2+t³.
The affine tetrahedral shape space can represent the uniform field exactly,
so no spatial approximation error contributes in this particular case.

The accepted state uses the numerical source integrals on two half steps.
Compute them independently by scalar trapezoid (Crank–Nicolson, CN) or
right-endpoint (backward Euler, BE) quadrature. On equal half steps of width h
the analytic final positive bias is h²/2 for CN and (3h+h²)/2 for BE, obtained
by summing the endpoint samples over the unit interval. Evaluate accepted
frame extrema, source energy, stored heat, ledger closure and method-specific
Richardson normalization against this independent scalar model at every
trial. The initial horizon-sized adaptive trial must reject. Verify that no
rejected trial advances the published field or ledger and that the solver
only emits two accepted half-step diagnostics for each accepted macro-step.

On the 384-tetrahedron grid, use 2, 4, 8, and 16 equal macro-steps. CN bias falls
from 0.03125 to 0.00048828125 K, exactly second order to the reported precision.
BE bias falls from 0.40625 to 0.04736328125 K, with observed rates approximately
1.0566, 1.0291 and 1.0148. In independent genuinely adaptive tests at 196,608
tetrahedra and 35,937 free temperatures, CN accepted 5 macro-steps and rejected 1;
BE accepted 8 and rejected 4. Their maximum deviations from the independently
integrated numerical temperature over all nodes and accepted frames were
8.706e-12 and 1.363e-11 K, respectively. Those deviations are not the errors
against the continuous analytic solution; the measured final temporal biases
were 0.00593208 K and 0.08830716 K at their different tolerances.
The worst absolute ledger closure across the CSV is below 7e-14 J.

Linux Release, GCC 14.2, Xeon Platinum 8573C. A single pinned core and 1 GiB
virtual cap were used for the 196,608-element runs. CN took 2.505/2.427 s and
46,488/46,460 KiB peak RSS; its two output rows were byte-identical (SHA-256
36cc6e617785b7db8d97d834a499151cb1b473b05971b8747f15b2dde44acbb1).
BE took 3.927 s and 46,120 KiB. Other cores were building during these short
measurements. They do not compare solver speed; the methods have different
tolerances and counts. This is not an endurance or nonlinear-material result.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_TESTS=ON
cmake --build build --target toxal_adaptive_cubic_time
ctest --test-dir build -R '^toxal_adaptive_cubic_time_' --output-on-failure
(ulimit -v 1048576; taskset -c 8 ./build/toxal_adaptive_cubic_time cn-large)
```

Select an available CPU instead of 8 if needed, and use `be-large` for the
other method. Standard output is deterministic numeric CSV. Standard error
contains elapsed solver seconds and, on Linux, peak process RSS in KiB.
Native Windows and commercial baselines were not tested.
