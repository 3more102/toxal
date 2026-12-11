# Share sealed static thermal material matrices

The prepared transient 3D solve assembled a static mass and stiffness
matrix once, but each step cache still made a private deep snapshot for
its static endpoints. An adaptive full-step and half-step slot could
both copy the same immutable prepared matrix. This change seals
prepared mass, stiffness and diagnostic-film matrices when assembly
finishes, and passes their shared read-only owners into the
existing exact cache. The dynamic path still owns independently assembled
endpoints as before. When conductivity is dynamic, the static stiffness
placeholder and static film already represent the same matrix; they
now share an owner too.

The solver retains the old exact-value cache key and arithmetic.
Equal left/right endpoints still occupy one snapshot, absent and
empty Robin remain distinct, and callers of the low-level snapshot
without a sealed owner still get a defensive deep copy. This is an
internal change; no public headers or data layout change. A lifetime
unit verifies two caches point to exactly the prepared coefficients,
keep them after preparation leaves scope, and release them after the
last operator slot is discarded.

## Reproduction

Build the Linux Release checkouts and compile
`verification/experiments/verify_main_dynamic_capacity_3d.cpp` against
each `build/libtoxal_core.a`. Use
`100000000 moving stretch OUT.trace` for the 18.87M case, with a Linux
virtual-space cap applied by `ulimit -v` in KiB. For the fixed-material
control, set `TOXAL_STATIC_MATERIALS=1` and use
`100000000 moving huge OUT.trace 2 --ledger OUT.ledger`.
The second case uses fixed capacity, fixed conductivity and fixed
Robin transfer, but a changing ambient so the fixed-coefficient
manufactured field is nontrivial. Compare both fields and the energy/CG
ledger. The conductivity contrast is 10^8 in both cases.

## Recorded dynamic-material result

Linux Release parent `c9fad3b`, implementation `08c110f`;
52/52 CTest groups and 501/501 unit cases passed. At 18,874,368
tetrahedra under 8,000 MiB virtual address space the temperature
trace and physical/CG summary matched exactly: 995 iterations,
4.93e-11 K analytical temperature error and 2.14e-11 J balance
closure. Trace SHA-256:
`3decb482ab1175a9b20fb74a5a9e9810b2ed88722030a2b083331a42a0633b9c`.

Peak virtual space remained 7,587,856 KiB; peak RSS was
7,456,844 KiB on the parent and 7,456,952 KiB on the candidate.
It did not lower process peak on this profile. A 7,150 MiB
candidate run failed to allocate during the second step; its
51,387,408-byte accepted prefix matched exactly.

The separate 24,576-tetrahedron adaptive case matched its 25 accepted
and two rejected attempts and exact cache counters. The invalid-capacity
case rejected sample 3,145,728 of the resumed 786,432-cell mesh, with
the same initial-only field and empty new-step ledger.

## Recorded fixed-material result

On 6,291,456 tetrahedra and 1,081,665 nodes, both builds took 655 CG
iterations. Temperature errors were 4.94e-11 K, independently derived
wall energy 9.97e-12 J and energy closure 1.25e-12 J. All 25,959,960
field bytes and two energy/CG ledger rows matched exactly. The
SHA-256 hashes are
`cd96da94eb4db49fb6a1b85e26476dcdd736a8761b0c666459da143c18ca6744`
(fields) and `0b6c459b9de7c70186845b8a5db1f84ba7fa10fc54a8e351cf0853f42d1280d4`
(ledger). RSS dropped from 2,381,548 to 2,126,756 KiB (248.8 MiB)
and virtual peak from 2,410,680 to 2,155,960 KiB (248.8 MiB).
Solver times were 83.48 and 83.11 s in single runs, not a timing gain.

Use `verification/experiments/run_static_owner_3d.sh` to run the
paired static fixture and optionally pass a Linux virtual space limit
in MiB. `TOXAL_STATIC_ROLLING=1` enables an eight-step check with
the first two accepted fields/diagnostics compared to the short run.

At a fixed 2,225 MiB Linux virtual-space cap, the candidate again
completed both steps with the exact fields and accumulated diagnostics.
The parent failed with `std::bad_alloc` during the second step. Its
17,306,640-byte initial/first-evolved prefix matched the reference.

An eight-step fixed-material run at the same 2,225 MiB limit
completed in 290.86 solver seconds, with 2,593 CG iterations;
this is a minutes-long run, not a long endurance certification.
All nine fields and eight diagnostics satisfied the physical
gates, and the initial and two evolved fields matched the short-run
prefix, including its two ledger rows. Peak RSS was 2,192,012 KiB
and virtual peak 2,220,976 KiB. Worst field error was 7.37e-11 K
and energy closure 9.53e-12 J. SHA-256:
`be414497b370d48df97e8409380c867bc2b7bc2f33f91a312d281acce2e80857`
(fields) and `86ac02ef1c64bd281bbc4c56468cb15dc0e92257c6544d9eaa90310b71dd9fb5`
(ledger).
