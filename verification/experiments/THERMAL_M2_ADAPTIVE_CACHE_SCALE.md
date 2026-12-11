# Bounded scale test for the adaptive thermal trial cache

This is the same manufactured mixed-boundary tensor/capacity problem,
solver tolerances, explicit IC(0), and three accepted adaptive steps as
[the smaller cache experiment](THERMAL_M2_ADAPTIVE_CACHE.md). Only
the structured tetrahedral grid size and retention of the full-step
cache vary. There are (6n^3) tetrahedra, ((n+1)^3) nodes, and
(n(n+1)^2) unconstrained degrees of freedom (the (x=0) plane is prescribed).
The problem reaches physical time 1.5 s; wall time is measured separately
and excludes building the external mesh. It is a scale test, not a soak.

Run the Linux driver from a Release build:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_TESTS=ON
cmake --build build --target toxal_adaptive_space_time_tensor
bash verification/experiments/run_adaptive_cache_scale.sh \
  ./build/toxal_adaptive_space_time_tensor 8 fresh-results
```

Choose a CPU in the process affinity mask and a new output directory. The
driver runs one process at a time with a 1 GiB virtual memory ceiling and
240 s timeout per process. It takes a baseline at (n=48), then compares
the two full-cache policies twice on (n=56), reversing order. For each
policy it scales the larger of the two observed (n=56) virtual peaks
by the free-DOF ratio, rounds up, and adds 32 MiB as launch headroom.
It only attempts (n=64) if that projection stays within the fixed
cap. This is an empirical launch rule, not a guaranteed upper bound.

Every tested point uses the analytic field and energy checks. At the
same mesh, the driver compares the numerical witness, trial logs,
accepted CG summary, operator/factor counts, and the fingerprint folded
over every published temperature. It does not compare field fingerprints
between different grids.

## Results

Seven fresh processes, GCC 14.2 Release on Linux with a shared Intel Xeon
Platinum 8370C, pinned to CPU 8. Neither building nor test runs overlapped
with this experiment. Times and peaks below are medians (one repeat for
the baseline, two for every other measured row).

| Tetrahedra | Free DOF | Full cache | Solver elapsed s | Peak RSS KiB | Peak virtual KiB | Accepted / rejected |
|---:|---:|:---|---:|---:|---:|:---|
| 663,552 | 115,248 | Released | 18.754 | 399,908 | 405,836 | 3 / 0 |
| 1,053,696 | 181,944 | Kept | 29.810 | 772,550 | 779,068 | 3 / 0 |
| 1,053,696 | 181,944 | Released | 30.855 | 627,434 | 633,980 | 3 / 0 |
| 1,572,864 | 270,400 | Released | 49.714 | 916,220 | 923,256 | 3 / 0 |

At 1,053,696 tetrahedra, release reduced peak RSS by 18.8% and increased
median wall time by 3.5% over two pairs; timing was not uniformly faster
or slower. All four runs matched numerical and attempt/CG witnesses.
On the 1,572,864-element grid, the two release runs took 48.214 and
51.213 s, both exactly repeated field fingerprints and numerical/trial
rows. The maximum verified errors on that grid were 7.87e-12 K field,
1.13e-11 J independent energy, and 1.80e-11 J absolute energy closure.
The release virtual peak of 923,256 KiB left 125,320 KiB of headroom
inside the 1 GiB cap. The keep policy was not run at (n=64):
its projected virtual memory would have exceeded the cap, which is
neither a measured failure nor a measured comparison at that size.
The smaller (n=48) control retained its existing exact witness.

See the [run measurements](../../docs/verification/thermal-m2-adaptive-cache-scale/runs.csv)
and [launch decisions](../../docs/verification/thermal-m2-adaptive-cache-scale/launch-decisions.csv).
Linux regression: 662 unit tests and 122 CTest groups passed. This
test changes no solver default, gives no new Windows, restart,
endurance or vendor measurement, and does not establish coverage
beyond the particular adaptive fixture and budgets shown.
