# 30.08-million-cell transient scale probe

This is a bounded Linux scale probe, not the continuous 20-million-cell
endurance test. It uses the same manufactured dynamic-capacity case as the
earlier one-step result, with piecewise conductivity contrast 1e8, mixed
Dirichlet/Robin boundaries, and two Crank–Nicolson steps of 0.125 s from
physical time 0.25 s. The 128×128×306 brick subdivision has 30,081,024
tetrahedra and 5,108,787 nodal temperatures.

Build the matching Release library with CMake, then run on a stable Linux
host with at least 133 MiB free at the evidence destination, enough spare
physical memory, and no competing benchmarks:

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_EXAMPLES=OFF
cmake --build build --target toxal_core
TOXAL_SCALE_STEPS=2 TOXAL_SCALE_VA_CAP_MIB=7200 \
  verification/experiments/run_thermal_scale30_probe.sh "$PWD" /path/to/new-output
```

The virtual cap is RLIMIT_AS, not a cap on RSS or on tmpfs usage. An
out-of-tree archive can be selected with `TOXAL_SCALE_CORE_ARCHIVE`; use
the same source revision for both headers and archive. The default is one
step, and the scale probe is capped at four. Longer tests belong to the
separate endurance launcher. The output directory must not already exist.

The witness independently checks nodal temperature, geometric wall flux,
source, storage, Robin/Dirichlet energy and true CG residual before
publishing each accepted field. The launcher audits the complete trace size,
every accepted ledger, timing phases, CG observations and observed peak
virtual memory. Only a successful solver return and a full audit produce
a pass marker. A solver failure or interrupted run is not a completed
scale probe even if it preserves a valid prefix. Logged solver time excludes
evidence callbacks and mesh creation; the CSV also reports witness time
around the solver including callbacks. Neither is process startup wall time.

## 7,200 MiB limit: verified first step, then a real failure

On Linux 6.18.64 x86-64, GCC 14.2 Release and Xeon Platinum 8573C, a
two-step request returned `std::bad_alloc` after the first accepted step
and published no second field or ledger row. The first step was accepted
at 293.042734543 solver seconds with reported peak RSS 7,224,540 KiB and
peak virtual size 7,296,264 KiB at that frame. The entire two-frame
field prefix and single diagnostic row reproduce the earlier successful
one-step SHA-256 values exactly. The prefix is valid; the strict two-step
audit rejects it. The failed allocation stage within step two was not
identified by this measurement.

A separate 7,800 MiB trial also failed before publishing step two. Its
accepted prefix is byte-identical to the 7,200 MiB trial. The unchanged
accepted-frame peaks cannot bound the allocation that failed afterward;
neither cap is a verified two-step requirement. Input validation, output
reuse, disk preflight and build-failure classifications were also checked
separately.

At 8,500 MiB the process was killed with exit code 137, again after the
identical first step. This is consistent with host memory pressure but
no host kill reason was available, so it is not attributed to OOM as a
confirmed fact. No two-step 30M run passed on this host. Raising the cap
again is not an adequate next action: first measure live memory at
second-step endpoint assembly and before factor replacement, where the old
CG factor and matrix owner may overlap the new arrays. This source-level
hypothesis is not a measured attribution.

All three accepted prefixes have the same field SHA-256
`de6dcdbcbd3c95ce883f169d2c1950c741a415fa5f2607686dc94cc2ad7e28e4`
and ledger SHA-256
`dfad165d5346e0dd9eaec4ff9f740cc1608f5d8054243e791bb4cd483bd9043f`.
The maximum first-step field error was 1.78e-10 K, geometric wall-energy
error 1.93e-11 J, closure error 6.10e-11 J, and true CG residual
8.51e-14 after 575 iterations. The wrapper's 11 audit tests and six
negative setup/staging checks passed. Native Windows and continuous
endurance remain unverified.
