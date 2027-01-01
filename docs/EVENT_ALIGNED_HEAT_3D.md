# Event-aligned fixed-step heat integration

`solve_event_aligned_heat_3d` is an optional native scheduling adapter around the already supported fixed BE/CN Cartesian 3D finite-volume solver. It is implemented in a standalone public header so the production stepper, existing fixed and adaptive APIs, inputs and tests remain unchanged.

The ordinary fixed solver applies interval-average load multipliers, conserving integrated source/flux but potentially blurring the time history of a source or wall switch. The adaptive solver already clips events, with step-doubling error control. The new scheduler serves a distinct use: fixed **maximum** step width with mandatory event-aligned partition, without an adaptive accuracy estimator.

- Takes the ordinary problem, uses `dt_s * steps` as terminal time and `dt_s` as a hard represented width cap.
- Validates every input schedule before advancing: strict increasing finite starts, first zero, finite nonnegative scales, all starts before horizon, independent face override only on a prescribed outward flux face.
- Finds the earliest next source/shared/override event, partitions the remaining interval evenly so no microscopic greedy tail is intentionally introduced, and never crosses a load switch.
- A one-representable-endpoint adjustment guards against rounded addition exceeding the width cap. If no positive width can be represented, returns TimeResolution instead of manufacturing a step.
- Calls the existing native solver once for each accepted interval, with constant loads on that interval. Body generation and individual wall multipliers are separated; an explicit face override replaces the shared flux schedule.
- Native energy rejection or linear nonconvergence returns unchanged last accepted state with the native failure status; rejected energy trial is separately identified at its proposed absolute end time. Accepted-step budget also returns only the accepted prefix.
- Each call rebuilds native factor/multigrid setup (no reuse), so the scheduler intentionally trades amortization for API isolation. Count includes rejected attempts. It does not guarantee smaller error or faster runtime. It is not an adaptive estimator, physical/continuum verification or real plant simulation.

## Reproduce

```sh
bash verification/experiments/event_aligned_heat/run.sh . /tmp/event-aligned-O2 O2
bash verification/experiments/event_aligned_heat/run.sh . /tmp/event-aligned-O1 O1
```

Requires a C++20 compiler and NumPy/SciPy. The independent Python oracle constructs the same small Cartesian-line heat model by separate code and compares each event-aligned and average-load end field with dense BE/CN. It also checks the accepted time/scale ledger per actual interval and computes a piecewise augmented-matrix-exponential continuous-time reference for the declared finite spatial model. Fixtures include equal-integral early/late source pulses (average-load control cannot distinguish their histories at a single step), independently overridden wall flux, heterogeneous capacities and a convection anchor. No physical measurements.
