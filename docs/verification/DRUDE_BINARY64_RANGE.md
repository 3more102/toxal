# Drude binary64 dynamic-range verification

The previous implementation squares a frequency ratio and divides a complex number directly, so representable final components can be lost to intermediate overflow or underflow. The exponent-separated fallback keeps signed mantissas and their binary exponents separate until final conversion. The bounded ordinary path is retained away from cancellation. Inputs and true nonrepresentable results retain their rejection contract.

## Reproduce

From a checkout containing the historical baseline commit de2630cffea3aca83b1096e9d082f3f92775ffe1, run `bash verification/experiments/drude_range/run.sh /tmp/toxal-drude-validation`. The driver compiles actual C++ optics code at -O1 and -O2 and compares both to an independently computed Python Fraction reference; existing optics reference checks run too.

Observed on a Linux binary64 native build: 3,038 synthetic cases (2,416 representable, 622 nonrepresentable). Baseline 297 failures, including 213 false overflow and 84 inaccurate or misclassified results. Candidate zero failures under the stated oracle tolerance. 99/100 ordinary output strings matched byte for byte; signed-zero formatting can differ even for equal values. Candidate O1 and O2 CSVs were byte-identical. Reference suite passed. These are bounded numerical stress cases and do not establish universal rounding guarantees or physical material accuracy. Full integrated CMake regression, other platforms and runtime profiling are not established by this scoped gate.
