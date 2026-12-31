# Driven passive Lorentz 1D periodic discrete energy ledger

The existing single-pole periodic Yee/ADE solver is extended through
a second entry point. Materials remain passive (positive epsilon-infinity,
nonnegative oscillator strength and damping); external mathematical
forcing is an explicitly declared additive Ampere displacement increment.
No external load, PML, field inference, or hardware is modeled.

At step j and electric node i, add source[j*n+i] to F in the original
Ampere update. In normalized E units this increment corresponds to
-dt*J_mid/epsilon0 if the prescribed impressed current is J_mid.
An empty source means no forcing; a nonempty source requires exactly
steps*n finite entries. The strict original electromagnetic CFL remains
required. The original source-free entry point is unchanged, including
its nondispersive delegation; the new auditing entry point uses the
shared ADE loop even for zero-strength media.

For E at integer step and H=Z0 H_actual at the preceding half-step,
all energies below are divided by epsilon0 per transverse area:

- Electric: dx/2 sum epsilon_inf E².
- Magnetic half-step: dx/2 sum H².
- Stagger correction: -dx*s/2 sum H_i (E_{i+1}-E_i).
- Positive modified field energy is evaluated by completing squares,
  avoiding subtractive cancellation against large polarization energy.
- Polarization potential: dx/2 sum p²/Delta.
- Polarization kinetic: dx/2 sum v²/Delta.

The material terms are omitted for zero strength. The exact local
midpoint balance adds impressed work dx E_mid source to modified
total energy, and removes dx*(gamma*dt)*v_mid²/Delta. Separate nonnegative
cumulative incoming and outgoing work use the per-node work sign.
Internal material exchange is dx E_mid (p_new-p_old); it cancels from
the total balance and enters the polarization-only balance.

The recorded signed defects are:
    total_new - total_initial - incoming + outgoing + damping
    polarization_new - polarization_initial - material_exchange + damping

Relative scales use the maximum initial/current energies and accumulated
work magnitudes (including absolute internal exchange for the material
ledger). No cancellation-based normalization by net work is used.
Output includes step 0, stride multiples and final step; reported maxima
refer only to recorded samples, not unobserved steps. An invalid or
excessive ledger count is rejected. A restarted call starts its own ledger;
source-work and damping totals add across contiguous restarts.

Example:
```cpp
auto result = toxal::optics::solve_driven_lorentz_fdtd_1d_periodic(
    dx, dt, material, E, H_half, p, v, steps, source_increments, 10);
```

Independent simultaneous 3x3 midpoint reference validates actual native
time steps for random-like heterogeneous mathematical dielectric
fixtures, including zero-pole and under-resolved stiff poles. A separate
uniform driven oscillator matrix-exponential continuum reference tests
time refinement; small discrete audit defects do not establish
continuum accuracy. Storage is O(n + recorded samples + caller-owned
source schedule); audit component reduction costs O(n) per record.
The result is an ideal numerical balance, not a safety or physical
material certification, and no 3D/anisotropic/device claim is made.
