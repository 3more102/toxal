# A lower-memory cache option for adaptive thermal trials

The adaptive controller compares a full-step solution with the two
half-step solution from the same accepted state. It normally keeps both
operator slots across attempts to recover cache hits on unchanged operators.
In a genuinely changing material case the full slot can pin its assembled
operator, both endpoint snapshots, and the IC(0) factor while the half
slot assembles different material. The temperature vector of the full
trial, not those matrices, is needed in the estimator.

`AdaptiveHeat3DOptions::release_full_trial_cache` opts in to dropping full
operator and factor ownership before the refined solve. It does not drop
the full temperature, the full solve's checks, either half solve, or the
half cache. It preserves cumulative operator and factor build counts.
The default is false. An unchanged-operator unit case verifies that this
path changes the full-trial operator and factor builds from one to four
on four equal attempts, while half cache reuse and the numerical outputs
remain unchanged. This is a deliberate memory-versus-rebuild tradeoff.

In the mixed tensor case, cache-profile output reports accepted attempt
records, accepted-half CG residuals, cache build counts, and a rolling
64-bit fingerprint of the IEEE-754 bytes of every published field.
Standard output still contains the numerical witness from the analytic
temperature and heat/flux checks. Peak RSS is a process high watermark;
Linux `VmPeak` separately reports peak virtual address space. Neither
counts only solver allocations.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_TESTS=ON
cmake --build build --target toxal_adaptive_space_time_tensor toxal_adaptive_cubic_time toxal_tests
ctest --test-dir build -R 'toxal_adaptive_.*cache_release|toxal_unit_tests' --output-on-failure
for policy in keep release; do
  (ulimit -v 1048576; taskset -c 8 ./build/toxal_adaptive_space_time_tensor 48 full adaptive-profile ic0 "$policy")
done
```

Use an available CPU instead of 8.

## Measured results

GCC 14.2 Release, Linux on a shared Xeon Platinum 8370C, CPU 8 pinned,
1 GiB virtual limit, 24 fresh measured simulations (three paired repeats
on each of two grids and two CG methods). The second round reversed
both the method order and the cache order. Values are medians and
show keep / release.

| Tetrahedra | Free DOF | CG method | Elapsed s | Peak RSS KiB | Peak virtual KiB |
|---:|---:|:---|---:|---:|---:|
| 196,608 | 34,848 | None | 5.010 / 5.026 | 140,424 / 117,220 | 145,444 / 122,332 |
| 196,608 | 34,848 | IC(0) | 4.024 / 4.077 | 152,808 / 124,284 | 157,824 / 129,360 |
| 663,552 | 115,248 | None | 23.594 / 22.964 | 466,880 / 376,348 | 472,752 / 382,248 |
| 663,552 | 115,248 | IC(0) | 17.109 / 17.330 | 478,764 / 399,952 | 484,656 / 405,836 |

On the larger grid peak RSS was 19.4% lower without the preconditioner
or 16.5% lower with IC(0). It was lower in all measured pairs.
Wall-time changes were mixed across pairs, so the result is a measured
memory reduction, not a general speedup. All pairs kept identical
temperature fingerprints, exact numerical witness rows, adaptive
attempt and certified CG records, and computed half-step build counts.
Full build counts also agreed on this changing-material fixture; its
full-cache entries were not reused. The stored analytic maxima over
both policies were 3.43e-12 K for field, 3.97e-12 J for independent
energy, and 6.35e-12 J for energy closure. Separate 196,608-element
insulated cubic CN and backward-Euler controls retained byte-identical
numerical and trial logs between policies, including rejected trials.

The [run CSV](../../docs/verification/thermal-m2-adaptive-cache/runs.csv)
contains raw per-run timings, peaks, counts and fingerprints. The effect
on wholly static operators cannot be extrapolated from the measured
dynamic case: the repeated-dt unit test establishes the real loss of
reuse. No native Windows, endurance, or cross-vendor result was run.
Linux regression: 662 unit tests and all 122 CTest groups passed.

### Fixed address-space control

At an identical 430,000 KiB `ulimit -v` on the same large IC(0) fixture,
the keep policy exited with a caught `std::bad_alloc` and emitted no
numerical rows. The release policy completed all three accepted steps
in 17.10 s with 399,964 KiB RSS, and its numerical CSV and field
fingerprint matched the unrestricted-budget release run exactly.
This is one deliberately restricted Linux experiment, not a production
minimum-memory guarantee. The cap is virtual address space, not RSS.
