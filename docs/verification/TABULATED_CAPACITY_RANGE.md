# Tabulated material capacity: high dynamic range

The tabulated thermal material law accepts a strictly increasing positive
temperature table with positive finite volumetric heat capacities. For
piecewise-linear C(T), the mean heat capacity over a temperature change
is the enthalpy secant

    Cbar(a,b) = integral_a^b C(T) dT / (b-a)

with Cbar(a,a)=C(a). The values are capacity in J/(m³ K), not energy.
The interpolation and integration refer only to the declared table; no
extrapolation or physical validity of extreme values is implied.

## Failure mechanism and repair

Previous interpolation, sequential mean accumulation, and grouped mean
construction used a single fractional weight and std::lerp. A tiny
temperature-width fraction can round to zero, or its complement to one,
even when multiplied by a large capacity it contributes a representable
amount. A large-capacity endpoint can also suffer cancellation in the
ordinary lerp expression when the result is many orders of magnitude
smaller.

For example, on temperature knots [1, 2, 3, 2^60] and capacity samples
[2^60, 2^60, 1, 1], the true mean is

    (2^60 + (2^60+1)/2 + (2^60-3))/(2^60-1)

which rounds near 2.5 in binary64; the legacy native sequential and
grouped evaluation returned 1. These values are deliberate numerical
stress inputs, not representative materials.

The new positive weighted mean retains the previous arithmetic when
its output is at least one eighth of the larger capacity (preserving
normal material-table behavior). For a result small relative to the
largest endpoint, it builds both nonnegative weighted terms from
frexp mantissas/exponents and combines them before scaling back.
This avoids prematurely rounding the small weight to zero, overflowing
the capacity–width product, or forming a fragile complement. The result
is clamped to the convex endpoint hull to guard rounding at finite range
limits. Exact endpoints preserve exact values.

The repair covers capacity sampling, sequential mean accumulation, and
the grouped dyadic segment block means; the same capacity sampling is
used by sensitivity value and affine-cell secant callbacks. Conductivity
tensor interpolation, derivatives, solver tolerances, and quadrature
orders remain unchanged.

This is a robust floating-point algorithm, not exact interval arithmetic.
The threshold is a numerical heuristic; no universal accurate-rounding
or physical-model error certificate is claimed. The implementation uses
ordinary binary64 arithmetic with gradual underflow and no unsafe
fast-math. Long grouped and sequential sums may round differently.

## Reproduce

Build the core normally; the public reader API is unchanged.

    bash verification/experiments/tabulated_capacity_range/run.sh \
      build/libtoxal_core.a /tmp/capacity-range-results
    python3 verification/experiments/tabulated_capacity_range/mutation.py /tmp/capacity-range-results

The driver exports exact binary64 table inputs and queries as hexadecimal
CSV. An independent Python Fraction oracle computes the mathematical
piecewise-linear integral using exact rational arithmetic; it verifies
the returned means, reversal identity and endpoint hull without using
the C++ implementation. The optional second argument to the oracle
points to results from the exact previous library, enabling direct
before/after analysis. The timing driver benchmark.cpp is deliberately
separate from deterministic scientific results; timings depend on host
load, compiler, table shape and query order.
