# Adaptive clock-grid scale witness

This measures the v143 temporal-grid correction on a manufactured insulated
rectangular body, not a new kernel change, endurance claim, or competitor
comparison. The box has volume 0.125 m³; conductivity is 0.001 and volumetric
capacity is 1 in consistent units. The uniformly applied source is
`q(t)=t-origin`; hence the temperature remains uniform. The independent
CN solution at 5 s is 12.5 K and the heat input is 1.5625 J. The BE discrete
references for two equal steps and for the rounded 2+3 s grid are 18.75 K
(2.34375 J) and 19 K (2.375 J), respectively. BE is compared with its
independently derived quadrature reference, not claimed exact for the PDE.

Both schemes ran on all three meshes at origin zero (ordinary) and binary64
origin 2^52 (rounded). Each result independently checks accepted-trial and
published-frame counts, field max error, source integration, energy closure
and the Richardson estimator. The 795,906-cell CN rounded case was repeated
as a separate process; neither the field fingerprint nor the numerical ledger
metrics changed. At the same scale, the no-midpoint control published only
the initial frame. A hybrid comparator using the v142 adaptive translation
unit and the otherwise identical v143 Release archive matched the large
ordinary CN output fields and diagnostic values bit for bit; the
large rounded case failed the independent temperature assertion.

| Tetrahedra | Nodes | Maximum field error (K) | Max closure (J) | Process RSS (KiB) | Solver range (s) |
|---:|---:|---:|---:|---:|---:|
| 24,576 | 4,913 | 4.395e-11 | 1.155e-14 | 8,232–8,236 | 0.119–0.126 |
| 196,608 | 35,937 | 3.454e-11 | 1.866e-14 | 47,612–48,248 | 1.174–1.360 |
| 795,906 | 140,608 | 3.014e-11 | 2.732e-14 | 188,548–190,696 | 3.095–3.584 |

Counts include 12 positive mesh/scheme/grid combinations, one additional
successful replay and one failing-clock control. Full raw metrics, including
wall time, are in [thermal-m2-adaptive-clock-scale.csv](thermal-m2-adaptive-clock-scale.csv).
Peak RSS is collected with Linux `wait4`; the 1,024 MiB cap is on virtual
address space, not RSS. Timings are illustrative one-macro-step measurements,
not a benchmark claim of improvement. Host Linux 6.18.64 x86-64, Xeon
Platinum 8573C, GCC 14.2 Release, CPU 8. The shared host also ran the regular
suite on other CPUs during the batch. 662 unit cases and 104 CTest entries
passed. Windows and vendor results are unmeasured.

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build --target toxal_core
c++ -O3 -DNDEBUG -std=c++20 -Iinclude \
  verification/experiments/verify_adaptive_clock_grid_scale_3d.cpp \
  build/libtoxal_core.a -o clock-scale
python3 verification/experiments/run_adaptive_clock_grid_scale.py \
  ./clock-scale NEW_RESULTS_DIR --cpu 8 --cap-mib 1024
```

Use an available isolated CPU on your host. An output directory must not
exist at invocation. A failed child or repeat mismatch cannot create the
completed results table.
