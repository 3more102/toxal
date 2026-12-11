# Dense-knot fallback: independent heat/energy and paired timing

A 449-row table on [296, 310] K with binary-exact 1/32 K knot spacing
represents exactly the same continuous piecewise-linear capacity as the
four-knot manufactured problem. Subdividing the material intervals
forces the existing conservative certificate to fall back; it does not
introduce new physical transitions. The problem is the same rotated,
spatially curved tensor with mixed boundaries and two fixed time steps.
The earlier measured speedups for mixed certification cannot be extrapolated here.

Both paths used interior Gauss5 for every counted capacity cell pass;
neither changed the Gauss8 physical storage audit. A separate direct
comparison requires identical terminal temperature arrays and an
identical field/ledger fingerprint. It also checks the independent
temperature and gradient against the analytic field and compares
the analytic simplex enthalpy with the energy ledger. All reported
metrics and comparisons use the same dense inputs for both modes.

| n | Tetrahedra | Sampled cell passes per run | Wall median sampled → opt-in (s) | Relative wall change | Capacity-stage median sampled → opt-in (s) | Peak RSS sampled → opt-in (KiB) |
|---:|---:|---:|---:|---:|---:|---:|
| 12 | 10,368 | 165,888 | 7.168581 → 7.309628 | +1.97% | 4.521480 → 4.624539 | 6,924 → 6,920 |
| 16 | 24,576 | 393,216 | 16.948384 → 16.843521 | -0.62% | 10.693669 → 10.648342 | 11,752 → 11,772 |

- **n=12**: individual paired wall changes +0.21%, +0.37%, +3.36%, +5.15%; independent max nodal error 0.0025505 K, RMS gradient error 0.038383 K/m, global physical energy defect 2.4155e-08 J.
- **n=16**: individual paired wall changes -0.13%, +0.91%, -1.00%, -4.60%; independent max nodal error 0.001555 K, RMS gradient error 0.028818 K/m, global physical energy defect 1.6104e-08 J.

Four fresh AB/BA pairs per mesh on one pinned CPU, Linux GCC Release,
768 MiB address-space cap. Per-path scientific stdout matched all four
runs and the direct comparator. Signed timings are descriptive only,
not confidence bounds; assembly and independent audit both integrate the
many-row table and can dominate the small certificate overhead. Peak
RSS includes the executable and solver, not a count of model allocations.
No solver or default behavior change; no platform-wide, endurance, or
vendor claim.

## Reproduce

After configuring and building Release with verification enabled, run:

```sh
python3 docs/verification/thermal-m2-hybrid-capacity-100k/run.py build/toxal_thermal_tabulated_storage dense-12 --cpu 8 --n 12 --pairs 4 --dense-knots
python3 docs/verification/thermal-m2-hybrid-capacity-100k/run.py build/toxal_thermal_tabulated_storage dense-16 --cpu 8 --n 16 --pairs 4 --dense-knots
ctest --test-dir build -R toxal_thermal_tabulated_storage_dense_fallback --output-on-failure
```

Use an allowed idle CPU. Full Linux regression: 647 unit tests and all
97 CTest groups passed; the legacy n=8 scientific output SHA is unchanged.
