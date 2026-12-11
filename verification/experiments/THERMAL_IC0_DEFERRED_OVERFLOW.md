# IC(0) backward scatter: experimental overflow-check placement

The current 20.45-million-element diagnostic spent about 71.55 of its
194.87 solver seconds applying IC(0). This experiment moves the
backward-scatter finiteness check from each edge to the destination row,
right before its triangular division. All operations and their floating
point order are unchanged for finite results.

A row scatters strictly to earlier columns. At that time its solved
value and all factor entries are finite. A nonfinite accumulator does not
become finite under FMA with the other operands finite, so the affected
row cannot feed another row unnoticed. Forward and backward division
checks remain. Multiple separate failures can surface in a different
order, and scratch may be partially updated on failure. This test does
not promise identical exception priority or floating-point trap behavior
for arbitrary invalid factors. The production dispatch and policy are
unchanged.

The small CTest exercises both portable and selected native routines:
bitwise disjoint and aliased results, signed tiny/large RHS values, and
four overflow origins/cases. The profile mode creates synthetic
seven-neighbor compact factors, warms both variants, switches AB/BA
order eight times per size, and compares the output bits after each
pair. Setup/factor construction is excluded from the apply timing but
included in cumulative process peak RSS. CPU pinning reduces scheduler
variation, not host contention.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_TESTS=ON
cmake --build build --target toxal_ic0_deferred_overflow
ctest --test-dir build -R '^toxal_ic0_deferred_overflow$' --output-on-failure
taskset -c 8 build/toxal_ic0_deferred_overflow profile
```

## Isolated end-to-end trial

Copy the dispatch source/header and factor header to a new directory.
Apply the follow-up diff only there, and replace only the dispatch
object in a copy of the Release archive. The production build is kept
untouched. This example assumes GNU tools and repository root:

```sh
trial_dir=$(mktemp -d)
cp src/linalg/ic0_apply_dispatch.{hpp,cpp} src/linalg/ic0_factor_kernel.hpp "$trial_dir/"
patch -d "$trial_dir" -p1 < verification/experiments/ic0-deferred-dispatch-profile.diff
c++ -O3 -DNDEBUG -std=c++20 -fPIC -Iinclude -c "$trial_dir/ic0_apply_dispatch.cpp" \
  -o "$trial_dir/ic0_apply_dispatch.cpp.o"
cp build/libtoxal_core.a "$trial_dir/libtoxal_core.a"
ar r "$trial_dir/libtoxal_core.a" "$trial_dir/ic0_apply_dispatch.cpp.o"
for variant in baseline trial; do
  core=build/libtoxal_core.a
  [ "$variant" != trial ] || core="$trial_dir/libtoxal_core.a"
  c++ -O3 -DNDEBUG -std=c++20 -Iinclude \
    verification/experiments/verify_adaptive_space_time_tensor.cpp "$core" -pthread \
    -o "$trial_dir/run-$variant"
done
# Repeat in AB, BA, AB, BA order, with separate logs for each process.
(ulimit -v 1048576; taskset -c 8 "$trial_dir/run-baseline" 48 full fixed-profile ic0)
(ulimit -v 1048576; taskset -c 8 "$trial_dir/run-trial" 48 full fixed-profile ic0)
```

On the Linux GCC 14.2 Release Xeon Platinum 8370C host with CPU 8
pinning and 1 GiB virtual limit, four paired six-step solves on
663,552 tetrahedra (115,248 active free DOFs) reduced median measured
IC(0) application time from 2.4363 to 2.2472 seconds (7.76%).
Median solve time moved from 12.1103 to 11.8681 seconds (2.00%;
three pairs faster, one slower). Median peak RSS was 272,320 versus
272,342 KiB. The temperature-error and heat-budget rows were byte
identical, as were each step's CG iterations and residuals.
In a separate 196,608-tetrahedron run, the six raw temperature arrays,
hexadecimal energy rows, and native v2 checkpoint were byte identical.

This is a small diagnostic baseline, not a change to the default
preconditioner. The ~2% total time difference is not sufficiently
consistent to ship the candidate, particularly given that the failure
priority can change and there is no matched large-frontier trial.

Two compact-factor sessions measured 32 pairs each. On the largest
synthetic factor (1,728,000 rows; 12,037,916 lower entries), the first
median fell from 47.476 to 43.934 ms (7.46%); the fresh rebuild fell
from 55.006 to 54.024 ms (1.78%). Peak process RSS with both test vectors
and the factor was 203,472 KiB. This spread reinforces the need for a
controlled larger end-to-end trial before changing the actual kernel.
[Compact timings](../../docs/verification/ic0-deferred-overflow/compact-factor-runs.csv),
[thermal timings](../../docs/verification/ic0-deferred-overflow/transient-runs.csv)
and [exact field/checkpoint digests](../../docs/verification/ic0-deferred-overflow/exact-fixed.sha256)
are retained. Fresh Linux Release: 662 unit tests and 127 CTest groups.
