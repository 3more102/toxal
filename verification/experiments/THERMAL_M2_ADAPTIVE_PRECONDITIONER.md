# IC(0) on two adaptive thermal fixtures

The fixed-step [CG comparison](THERMAL_M2_CG_STAGE_PROFILE.md) showed that
IC(0) could trade more memory for shorter runtime. This follow-up tests the
native adaptive entry point with the default unpreconditioned CG and
explicit natural-order IC(0), both at the same CG tolerance (1e-13 relative,
1e-14 absolute). Nothing changes in the production solver or its defaults.

- **Cubic uniform insulated cube:** the source is 3t² and the continuous
  solution is 2 + t³. Accepted fields are checked against independent
  scalar integration using the accepted two-half-step quadrature. The
  temporal discretization bias is reported separately. The larger CN
  and backward-Euler fixtures both reject their initial trial, verify
  the normalized error and decision on every attempted step, and verify
  that rejected attempts publish no field or energy ledger.
- **Mixed-boundary tensor cube:** spatially and temporally varying
  conductivity tensor, time-dependent storage and film coefficient, and
  independent manufactured heat/flux oracles. It advances three
  accepted macrosteps without rejection. This is a distinct adaptive
  workload, not a second rejection experiment.

Both probes report trial start time, step, normalized error and acceptance
in profiling mode and explicitly check the certified CG residual for every
accepted half-step solve. The accumulated CG iteration count covers those
accepted half-step solves only, not the discarded full steps or rejected
attempts. Wall time includes the adaptive controller and all candidate
linear solves; it excludes the construction of the fixture, and peak RSS
is process-wide. Numerical witness rows are printed to standard output;
trial and timing rows are printed to standard error.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_TESTS=ON
cmake --build build --target toxal_adaptive_cubic_time toxal_adaptive_space_time_tensor
ctest --test-dir build -R 'toxal_adaptive_(cubic_time|space_time_tensor).*ic0' --output-on-failure
for pc in none ic0; do
  (ulimit -v 1048576; taskset -c 8 ./build/toxal_adaptive_cubic_time cn-large "$pc")
  (ulimit -v 1048576; taskset -c 8 ./build/toxal_adaptive_cubic_time be-large "$pc")
  for n in 32 48; do
    (ulimit -v 1048576; taskset -c 8 ./build/toxal_adaptive_space_time_tensor "$n" full adaptive-profile "$pc")
  done
done
```

Use an available CPU instead of 8. Fresh processes matter for peak RSS.

## Measured results

Twenty-four fresh Linux processes (two methods x four configurations x
three repetitions), GCC 14.2 Release on Xeon Platinum 8370C, pinned to CPU
8, 1 GiB virtual memory cap. The second round reversed the order. No local
compile or test suite ran during measurement. The host was not reserved.
Numbers in slashed columns represent default CG / IC(0).

| Fixture | Tetrahedra | Free DOF | Accepted / rejected attempts (both) | Median elapsed s | Median peak RSS KiB | Accepted half-step CG iterations |
|:---|---:|---:|:---|:---|:---|:---|
| Cubic CN | 196,608 | 35,937 | 5 / 1 | 2.044 / 1.562 | 46,460 / 63,188 | 740 / 193 |
| Cubic BE | 196,608 | 35,937 | 8 / 4 | 4.109 / 2.925 | 46,072 / 64,508 | 1,274 / 341 |
| Tensor CN | 196,608 | 34,848 | 3 / 0 | 5.639 / 4.873 | 140,400 / 152,792 | 2,101 / 542 |
| Tensor CN | 663,552 | 115,248 | 3 / 0 | 28.928 / 18.069 | 466,872 / 478,792 | 3,050 / 795 |

The largest adaptive case's median elapsed fell 37.5% with 2.6% more RSS.
Across the three repetitions the default took 25.373–30.659 s and IC(0)
17.887–18.578 s. IC(0) was slightly slower in one small tensor comparison;
memory increased in every configuration and by roughly 40% on cubic BE.
The independent field error was at most 3.43e-12 K for the large tensor
case, with independent energy error at most 3.97e-12 J and absolute
balance residual at most 6.35e-12 J. The cubic case matched its discrete
analytic reference within 1.37e-11 K; its separate continuous-time
quadrature biases were approximately 0.005932 K (CN) and 0.088307 K (BE)
at different local tolerances; these biases are not spatial error or
a controlled CN-versus-BE speed comparison.

Accept/reject decisions matched in all method pairs. Attempt start and step
sizes agreed within 1.4e-12 s for cubic and exactly for tensor. Worst
cross-method normalized estimator differences were 1.04e-11 in cubic and
7.02e-6 in tensor; all tensor estimates remained far from rejection
threshold 1. Numerical witnesses repeated byte-for-byte across the three
repetitions of each configuration; the existing 196,608-element default
tensor witness remained byte-identical. The cross-method witnesses need
not be bitwise identical. See [run results](../../docs/verification/thermal-m2-adaptive-preconditioner/runs.csv)
and [attempt records](../../docs/verification/thermal-m2-adaptive-preconditioner/attempts.csv).

Linux regression: 662 unit tests and 120 CTest groups passed. No new
Windows, endurance, restart, or competitive vendor check was performed.
The adaptive runtime difference here does not establish a universal
improvement or justify a default change.
