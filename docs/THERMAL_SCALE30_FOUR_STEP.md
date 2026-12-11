# Reproducible four-step 30M thermal scale gate

This is a Linux single-process manufactured transient solve using P1
tetrahedra, variable capacity, prescribed temperature on one x-plane
and a time-varying Robin condition on the opposite x-plane.
The 128 × 128 × 306 box gives 30,081,024 tetrahedra and 5,108,787 scalar
nodal unknowns. The left plane prescribes 39,603, leaving 5,069,184 free.

After building a Linux Release static `toxal_core`, run:

```sh
TOXAL_SCALE_CORE_ARCHIVE="$PWD/build/libtoxal_core.a" \
TOXAL_SCALE_EARLY_RELEASE=1 TOXAL_SCALE_VA_CAP_MIB=7800 \
TOXAL_SCALE_CAPACITY=dynamic TOXAL_SCALE_STEPS=4 \
  bash verification/experiments/run_thermal_scale30_probe.sh "$PWD" /tmp/new-scale30
python3 verification/experiments/verify_scale30_repeat.py /tmp/new-scale30
```

Use a new directory and one run per host, with RAM beyond the process cap.
The raw frames use roughly 200 MiB. The main audit verifies each step,
the analytical field and energy, and memory. The repeat checker compares
the first three frames and first two ledger rows with the archived
two-step trajectory. Treat a cross-architecture byte mismatch separately
from numerical accuracy; evaluate the numerical gates independently.

| Metric | December 8 result |
| --- | ---: |
| Accepted steps / total fields | 4 / 5 |
| Continuous solver time | 965.715197 s |
| Peak resident memory | 7,773,164 KiB |
| Peak virtual memory | 7,844,768 KiB |
| Virtual cap | 7,800 MiB |
| Max temperature error | 3.053 × 10⁻¹⁰ K |
| Max wall-energy error | 4.076 × 10⁻¹¹ J |
| CG preconditioner time / calls | 350.269 s / 2,293 |
| CG matrix–vector time / calls | 331.237 s / 2,301 |

The original trajectory matched byte-for-byte; a mutated ledger prefix
was rejected. The two-step and four-step times do not form a same-host
optimization comparison. This is not a 30M endurance or checkpoint
recovery qualification. Native Windows and commercial runs are not measured.

Recorded host: Linux x86_64, GCC 14.2.0, INTEL(R) XEON(R) PLATINUM 8573C.
