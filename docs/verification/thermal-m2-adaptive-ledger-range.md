# M2 adaptive thermal energy ledger: finite half-steps, overflowing accepted interval

The adaptive 3D controller estimates the temporal error with one full step and
two half-steps, accepting the fine solution. The temperature error does not
bound its energy diagnostics. Check each reported combined ledger channel for
finiteness before accepting and notifying the caller. A nonfinite sum fails
with `std::overflow_error`, leaves previously issued callbacks as the only
accepted prefix, and does not clamp energy or cancel across different
channels. Finite sums use the same arithmetic as before.

## Independent manufactured reference

Use a unit tetrahedron (volume 1/6) whose four nodes are held at zero temperature
in the numerical test. Apply spatially constant source pulses that are zero at
each 16-second interval boundary and are triangular in time. A pulse of peak
Q at the midpoint contributes (8 s × Q)/6 = 4Q/3 per interval. Each fixed
Crank–Nicolson half-step gives 2Q/3, with equal and opposite boundary energy;
the field and the physical energy balance stay exactly zero.

The first pulse has Q=8e307 W/m³ and finite combined source energy
1.0666666666666668e308 J. The second pulse has Q=1.6e308 W/m³. Its two
individual half-step energies are finite (1.0666666666666668e308 J each),
but their total is outside the binary64 range. The previous implementation
published a t=32 callback with positive/negative infinities in the ledger and
zero residual. The fix rejects it before the callback; t=16 still succeeds.

Reproduce using the Release test binary and select
`adaptive_heat_3d_rejects_aggregate_energy_overflow_before_publication` from the
test output. The test also checks the fixed half-steps against the independent
reference and that the adaptive callback sequence is exactly t=0 and t=16.
This is a floating-point range regression, not a physical benchmark, a long
endurance run, or a performance or cross-platform claim.
