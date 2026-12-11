# Releasing the half-step cache between adaptive attempts

The existing full-release option frees the full trial's operator,
endpoint snapshots and IC(0) factor before the two half solves. The
refined operator cache can still outlive that pair and coexist with
the next full trial. The independent option
`AdaptiveHeat3DOptions::release_half_trial_cache_after_pair` drops
that ownership after both half solves return. It never drops the
full or refined temperature used by the estimator, changes the
threshold, or skips any physical or linear-solver checks. Both
half solves still share the half-step slot within the pair. Both
release options default to false.

Previous accepted steps survive a rejected next attempt unchanged.
The analytic cubic fixtures exercise rejection for Crank–Nicolson and
backward Euler. A static repeated-dt unit test also explicitly checks
the tradeoff: half operator and IC(0) builds rise from one to four
across four identical attempts, not to eight, because the two
halves can still share an operator within each attempt. The two
policies have different appropriate use cases.

To reproduce the dynamic-matrix comparison on Linux, after a Release
build with tests enabled, run the following in fresh processes:

```sh
for n in 56 64; do
  for policy in release release-both; do
    (ulimit -v 1048576; taskset -c 8 ./build/toxal_adaptive_space_time_tensor \
      "$n" full adaptive-profile ic0 "$policy")
  done
done
for scheme in cn be; do
  for policy in release release-both; do
    (ulimit -v 1048576; taskset -c 8 ./build/toxal_adaptive_cubic_time \
      "$scheme-large" ic0 "$policy")
  done
done
```

Choose a CPU in the process affinity mask. The comparison holds the
mesh, material parameters, timestep controller, manufactured
reference and IC(0) choice fixed. Solver elapsed includes all trial
solves and controller work, excluding external mesh construction.
Peak RSS and virtual address space are whole-process high-water marks.

## Results

Eight fresh matched tensor runs on Linux, GCC 14.2 Release, Xeon
Platinum 8370C, pinned CPU 8, 1 GiB virtual limit. The second pair
reversed order. Four additional cubic rejection-control processes
confirmed exact output, attempt logs and residual records across
cache policies. The tensor table compares full-release only with
both releases enabled, all with explicit IC(0). It does not compare
against the default cache at the largest size.

| Tetrahedra | Free DOF | Median RSS KiB, full only / both | Peak virtual KiB, full only / both | Median solver s, full only / both |
|---:|---:|:---|:---|:---|
| 1,053,696 | 181,944 | 627,422 / 445,830 | 633,980 / 452,364 | 31.924 / 33.958 |
| 1,572,864 | 270,400 | 916,218 / 626,506 | 923,256 / 633,592 | 51.468 / 52.700 |

On the larger case the second release reduced resident peak use by
31.6% and increased median solve time by 2.4%. On the middle grid it
reduced peak RSS by 28.9% with a median time increase of 6.4%.
The two policies returned byte-identical numerical rows, adaptive
attempt/CG/cache records and identical published-field fingerprints
on each measured grid. The largest case reproduced its previous
fingerprint and had worst analytical temperature error 7.87e-12 K,
independent energy error 1.13e-11 J, and balance residual no larger
than 1.80e-11 J. All three steps on that case were accepted. See
[per-run data](../../docs/verification/thermal-m2-half-cache-screen/runs.csv).

All 662 unit tests and 123 CTest groups passed on Linux. These are
memory-bound short simulations only; no new endurance, restart, Windows,
or competitor result was measured.

Under a separate, identical 740,000 KiB virtual cap on the 1,572,864
tetrahedron fixture, full-only release exited with a caught
`std::bad_alloc` and no final numerical CSV rows. Releasing both slots
finished all three steps, with the same field fingerprint and exact
numerical, attempt, CG and build records as the 1 GiB experiment.
This cap intentionally isolates memory behavior on this host. It is
not a claimed minimum for other workloads, and absence of final CSV
rows is not a claim about progress made inside the failed call.
