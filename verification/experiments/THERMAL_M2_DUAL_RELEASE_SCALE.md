# Dual cache release: bounded adaptive scale follow-up

This test extends the [same dynamic tensor/adaptive fixture](THERMAL_M2_ADAPTIVE_CACHE_SCALE.md)
with both [cache release policies](THERMAL_M2_HALF_CACHE_SCREEN.md) and
explicit IC(0), holding the material, thermal boundary conditions,
error estimator and acceptance criteria fixed. It does not change the
production default. The three accepted macrosteps span 1.5 seconds of
physical time; the elapsed numerical solve is measured separately.

On Linux with a Release build and tests enabled:

```sh
bash verification/experiments/run_adaptive_cache_scale.sh \
  ./build/toxal_adaptive_space_time_tensor 8 fresh-results both
```

Use an available CPU and a fresh output directory. One process at a
time uses 1 GiB of virtual address space and a 240 s watchdog. The
driver runs an (n=64) anchor, projects the larger mesh from the
free-DOF ratio and adds 32 MiB headroom. A passing projection permits
two (n=72) runs; the ceiling is still enforced independently since
the projection is not a proven upper bound. Fields, adaptive trial
decisions, residuals, and energies are checked against the same
previous references; numerical witness rows and published field
fingerprints must also repeat across the two larger runs.

`n` is the number of structured grid intervals per axis. The mesh
has (6n^3) tetrahedra; ((n+1)^3) nodal temperatures include the
prescribed (x=0) face, leaving (n(n+1)^2) free DOF.

## Results

Three fresh matched-environment processes, Linux GCC 14.2 Release,
Intel Xeon Platinum 8370C, pinned CPU 8. The (n=64) anchor reproduced
its previous numerical witness and field fingerprint exactly. The
larger projected peak including headroom was 931,813 KiB, below
1,048,576 KiB; the observed peak was 915,080 KiB.

| Tetrahedra | Nodes | Free DOF | Accepted / rejected | Solver seconds | Peak RSS KiB | Peak virtual KiB |
|---:|---:|---:|:---|:---|:---|---:|
| 1,572,864 | 274,625 | 270,400 | 3 / 0 | 50.359 | 626,556 | 633,592 |
| 2,239,488 | 389,017 | 383,688 | 3 / 0 | 76.228, 75.238 | 905,736, 905,744 | 915,080 |

The two larger runs produced identical numerical and adaptive/cache
witnesses and identical published-field fingerprints. Worst field
error was 5.16e-12 K and independent energy error 4.18e-12 J.
Absolute energy closure was no greater than 4.14e-12 J. There were
1,162 CG iterations in the accepted half-steps per run; the worst
certified residual was 4.53e-13, within the configured tolerance.
Peak virtual address space left 133,496 KiB under the process cap.
The larger point has no same-size comparison with cache retention,
and these timings are not endurance or vendor measurements.

See the [run CSV](../../docs/verification/thermal-m2-dual-release-scale/runs.csv).
Linux passed all 662 unit tests and 123 CTest groups. No restart or
Windows claim. No production kernels or defaults changed.
