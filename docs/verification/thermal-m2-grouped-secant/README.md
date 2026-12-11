# Opt-in grouped averaging over dense thermal material intervals

Temperature-dependent heat capacity remains piecewise linear. The new
`read_tabulated_thermal_material_3d_grouped` reader builds aligned dyadic
block **means**, not cumulative integrated enthalpy. With at least 16
interior knots in the query it visits a logarithmic number of complete
spans, plus the two partial end segments. Means are combined by normalized
positive interval weights; this avoids both capacity-times-temperature
overflow and subtracting nearly equal cumulative enthalpies. For short
intervals it uses the existing sequential arithmetic. The original
reader and all production call sites remain unchanged.

## Range oracle and isolated lookup timings

4096 nonuniform tabulated rows, strongly nonmonotonic positive capacity.
Independent long-double reference clips the exact trapezoid of every
piecewise-linear segment and sums its normalized contribution. 1024
queries per profile, including swapped endpoints, domain rejection,
ULP-near knots and coincident endpoints. An additional range treatment
at temperature and capacity magnitudes around 10^298 and 10^302 yields a
finite, symmetric mean although an unnormalized product would overflow.
The retained reference tolerance is 3e-12 relative. Short, same-cell and
knot-neighbor values equal the default reader exactly.

Four paired AB/BA runs. The wall times below are inside the lookup loops.

| Workload | Sequential median (s) | Grouped median (s) | Relative time change |
|---|---:|---:|---:|
| same_cell | 0.026718 | 0.025797 | -3.45% |
| short_span | 0.037634 | 0.035860 | -4.71% |
| full_span | 0.289956 | 0.005429 | -98.13% |
| knot_neighbors | 0.027283 | 0.027472 | +0.69% |
| medium_span | 0.070849 | 0.072605 | +2.48% |

The full-span effect is large. The medium-span timings expose a tradeoff:
the second endpoint lookup and grouping do not pay off uniformly. This
is an opt-in reader, not a blanket replacement for arbitrary tables.
Timing tests are deliberately separate from correctness gates.

## Actual nonlinear thermal solve

Using the same 449-row fixture for both paths, 24,576 tetrahedra,
4,624 free temperatures, two fixed physical time steps, 393,216 sampled
cell passes per run. Both use interior Gauss5 and independent Gauss8
storage audit; no analytic-capacity certificate is enabled in this comparison.

Whole executable wall median 15.889571 → 8.835029 s
(44.40% lower, two fresh AB/BA pairs);
maximum per-process peak RSS 11,692 → 11,220 KiB.
Each mode's repeated scientific stdout is byte-identical. The direct
comparison evaluates both actual temperature arrays; maximum terminal
change 1.1937e-12 K, grouped independent absolute physical residual
1.610355e-08 J. Unchanged independent field,
gradient and heat-balance gates; no numerical error tolerance relaxed.

INTEL(R) XEON(R) PLATINUM 8573C, one pinned CPU 8, c++ (Debian 14.2.0-19) 14.2.0, Release Linux,
768 MiB per-process address-space cap. 647 unit tests and 98 CTest groups
passed; legacy n=8 scientific stdout unchanged. No endurance, platform-wide
speedup, Windows, or vendor comparison.

## Reproduce

From a Release build with verification targets:

```sh
ulimit -v 786432
taskset -c 8 build/toxal_thermal_tabulated_intervals 4096 --compare-grouped
taskset -c 8 build/toxal_thermal_tabulated_intervals 4096 --benchmark-sequential
taskset -c 8 build/toxal_thermal_tabulated_intervals 4096 --benchmark-grouped
taskset -c 8 build/toxal_thermal_tabulated_storage 16 --dense-compare-grouped-capacity
```

For process-level timing, run `16 --dense-sampled-capacity` and
`16 --dense-grouped-capacity` separately in AB/BA order and collect peak RSS.
The comparator process is not included in the matched wall numbers.
