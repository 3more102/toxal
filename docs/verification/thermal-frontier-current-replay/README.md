# Current fixed thermal frontier restart diagnostic

Local source state `7b6bd8c551d92bf515a208f5ff2ef3a66b501d9a`,
GCC 14.2 Release core. Diagnostic on AMD EPYC 9V74, pinned CPU 8,
6,500 MiB virtual cap, bounded trace and opt-in early IC(0) release.
One run, no same-host performance baseline.

- Mesh: 20,447,232 tetrahedra, 3,477,969 nodes, 3,451,008 free DOFs.
- Two accepted fixed steps; 194.874 s continuous solver time, excluding
  witness work; 211.893 s witness elapsed; 7 min 16 s for all checks.
- Peak RSS 5,284,732 KiB; peak virtual 5,409,740 KiB. Maximum temperature
  error 2.389e-11 K; wall-energy error 4.070e-11 J; balance 3.742e-11 J.
- Fresh native v2 replay of the second step: 107.299 s witness elapsed.
  Two temperature frames (55,647,504 bytes) and the accepted suffix
  ledger matched byte-for-byte. Both failure controls rejected cleanly.
- All three frame digests match the recorded earlier full-run prefix.
  This is a correctness comparison only, not a timing comparison.
- Of 194.874 s continuous solve time, 144.961 s was in the linear
  solve, including 71.550 s in IC(0) applications and 53.990 s in
  sparse matrix–vector products. These breakdown columns are nested,
  not additional time. Profile IC(0) application next.
- Compact evidence retained; raw native checkpoint compressed locally
  from 833,732,714 to 127,016,845 bytes and decompressed byte-for-byte
  against the original before releasing the uncompressed copy.

A separate idle continuity probe stopped after 90.011 s with no
completion record. The lease was released and the next attachment
showed a different host boot. The active same-session diagnostic above
does not resolve that cross-session risk. Neither run establishes a new
one-hour or half-hour qualification. The numerical kernel is unchanged.
