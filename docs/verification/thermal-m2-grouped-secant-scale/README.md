# Scale verification of the dense-table grouped secant

This qualifies the existing opt-in grouped table reader on **82,944
tetrahedra, 15,000 free unknowns, and 625 prescribed temperatures**.
Two physical steps on the same curved tensor and mixed boundaries as
the smaller [24,576-element grouped witness](../thermal-m2-grouped-secant/).
The 449-row dense input, time grid, material interpolant, physical
accuracy gates and solver settings are identical in each matched pair.
Both paths use Gauss5 assembly and the independent Gauss8 audit. Neither
uses the affine-capacity certificate; the sparse-table speedup from that
separate setting does not compound with the result reported here.

| Metric | Sequential | Grouped |
|---|---:|---:|
| Whole process median (s) | 58.675528 | 32.167304 |
| Capacity-stage median (s) | 36.972193 | 19.984547 |
| Maximum measured peak RSS (KiB) | 31,416 | 31,392 |
| Analytical max nodal error (K) | 0.0007668848 | 0.0007668848 |
| Analytical gradient RMS error (K/m) | 0.01922848 | 0.01922848 |
| Independent physical energy defect (J) | 2.12643e-09 | 2.127435e-09 |

Whole process wall is 45.18% lower (4/4 pairs);
capacity stage 45.95% lower. Both executed
1,327,104 sampled cell passes per solve,
counted over nonlinear iterations and both steps. Repeated scientific
stdout is byte-identical *within* each mode. A separate direct comparator
finds maximum terminal field difference 2.6148e-12 K.
The runner additionally gates independent nodal error (<0.001 K),
gradient RMS (<0.021 K/m), manufactured source (<2e-5 J), physical energy
closure (<2e-8 J), and audit disagreement (<2e-8 J) on both paths.

INTEL(R) XEON(R) PLATINUM 8573C, CPU 8 pinned, c++ (Debian 14.2.0-19) 14.2.0, Linux Release.
Four fresh AB/BA pairs, per-process 768 MiB address-space cap, separate
comparator not used for timing. All 647 unit tests and 98 CTest groups
passed; legacy n=8 output digest unchanged. Grouped mode without dense
knots is rejected by the runner. No default solver behavior changed.
This is not an endurance result or a comparison with another product.

## Reproduce

From a configured Release build with verification targets enabled:

```sh
python3 docs/verification/thermal-m2-hybrid-capacity-100k/run.py build/toxal_thermal_tabulated_storage dense-24 --cpu 8 --n 24 --pairs 4 --dense-knots --grouped-secant
```

Select an idle CPU allowed by the current process.
