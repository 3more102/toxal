# Certified affine capacity: 100,000-free-unknown scale witness

Same curved, rotated, mixed-boundary fixture and same solver policies as the
preceding [82,944-element run](../thermal-m2-hybrid-capacity-scale/). Two fixed
physical steps on a 46 × 46 × 46 box subdivision: 584,016 P1 tetrahedra,
103,823 nodes, 2,209 prescribed temperatures and **101,614 free unknowns**.
This change raises only the opt-in experiment size limit; it does not change
the solver, material law, production defaults or numerical tolerances.
The other experiment modes remain capped at 24; invalid limits were checked.

## Reproduce on Linux

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_TESTS=ON -DTOXAL_BUILD_EXAMPLES=ON
cmake --build build
python3 docs/verification/thermal-m2-hybrid-capacity-100k/run.py build/toxal_thermal_tabulated_storage capacity-100k --cpu 8
```

Select an allowed idle CPU and a nonexistent output directory. The runner uses
fresh processes in AB/BA order with a 768 MiB address-space cap, 300 s process
limit, and `wait4` peak RSS. Wall measures the entire executable, not solely
the linear solver. Each mode must reproduce its scientific CSV byte-for-byte.
One separate comparator process runs both modes and verifies the computed
temperature fields, gradient error and energy differences with unchanged
numerical gates. Its run is not a timed pair. The output shows cell *passes*
across nonlinear preparations, not additional mesh elements.

| Metric | Sampling only | Certified hybrid |
|---|---:|---:|
| Wall median, two runs (s) | 127.823704 | 87.445385 |
| Capacity stage median (s) | 72.507037 | 30.702411 |
| Maximum process peak RSS (KiB) | 197,356 | 197,412 |
| Max error vs exact nodal temperature (K) | 0.00024180051 | 0.00024180051 |
| RMS error vs exact temperature gradient (K/m) | 0.010038102 | 0.010038102 |
| Independent physical global defect (J) | 1.4996241e-09 | 1.4958101e-09 |

Wall fell 31.59% (2/2 pairs); capacity stage fell 57.66%.
At most 1.478e-12 K separates the terminal fields. Hybrid selected
analytic integration for 6,000,240 of 9,344,256 cell
passes; the rest used the same sampling rule as baseline. Separate checks use
the prescribed mixed-boundary fluxes, independent simplex enthalpy and
manufactured solution, and unchanged Gauss8 physical storage audit. The
100k runner independently gates max nodal error (5e-4 K), gradient RMS
(0.015 K/m), manufactured source gap (2e-5 J), physical ledger closure
(2e-8 J) and independent audit disagreement (2e-8 J) on both paths.

Build and regression: Release Linux 647 unit tests, 96 CTest groups, unchanged
legacy N=8 digest and both oversized input rejections. See `paired.csv`,
`compare.csv` and recorded timing logs. These are two-step runs on one fixture
and two matched pairs, not an endurance, Windows, multi-core scaling,
COMSOL or Ansys result.
