# Finite destination loads after intermediate cut underflow

On a binary64-intermediate implementation, the cut edge products can
underflow before multiplying by the dimensional source and Jacobian.
For a single positive corner with value `p` and three negative corners
with value `-q`, the cut ratio is `r=p/(p+q)`. The exact volume heat
is `abs(J)*p*r^3/24`; the three opposite P1 moments each equal
`abs(J)*p*r^4/120`. A vanishing intermediate is therefore not evidence
that the final source should vanish.

The regression uses `p=2^-160`, `q=2^200`, and `J=2^1000`; the
unscaled binary64 cut rounds to zero but the active moment is approximately
`2^-240/24` and each inactive moment is approximately `2^-600/120`.
The omitted relative terms are far below binary64 resolution. Tests move
the active corner through all four indices and separately check the
two- and three-positive topologies against beta-moment integrals.

For narrow intermediate types and a wide source exponent span, the
integrator retains a signed integer exponent and a positive mantissa
through geometry and moment assembly. The mantissa still rounds at
each arithmetic operation, but the destination exponent range is
applied only to the restored load. Positive-only sums do not require
subtracting nearly equal values or recovering a cut weight as `1-r`.
Normal-span inputs on narrow platforms use ordinary arithmetic; the
existing wide-exponent Linux path uses the original operations. This does not remove underflow when the **final** load itself is
unrepresentable.

The complete native one-tet solve uses a unit Jacobian with all four
temperatures set to 0, a 0.25 s step, `p=2^650` and `q=2^1010`.
The independent deposited heat is `2^-432/24` J. The energy ledger
must account for equal outward Dirichlet reaction and zero storage.
This is a numerical range stress case, not a claim about a physical
engineering material. The same production translation unit was also
built separately on Linux with explicit binary64 intermediates, once
using the prior algorithm and once using the new selector. It is not
a native Windows build. No long-duration run or cross-product
comparison is represented by this probe.

## Reproduction and measured results

Build with GCC 14.2 in Release on Linux and link the
[native range probe](native_range_probe.cpp) against `libtoxal_core.a`.
To reproduce the sensitivity to intermediate format, compile
`transient_heat_3d.cpp` in separate objects against the corresponding
internal source header: for the reference header (commit `7c97fb6`),
replace its `long double` intermediates with `double`; in the candidate
header call the unchanged selector with `double` instead of
`long double`. Link each object before the normal static archive.
The [reference emulation](binary64-before.txt) reported 0 J; the
[candidate emulation](binary64-after.txt) and the unmodified Linux
candidate both reported 3.7569086172630759e-132 J deposited, its
negative as the signed Dirichlet contribution, and zero residual.

An ordinary 663,552-tetrahedron native solve using the existing oblique
cut fixture, 117,649 temperatures and a single BE step preserved all
field bytes and the ledger against the prior native Linux binary. The
temperature SHA-256 was
`51828ce63fdb900f60de83d6cbe5e6e7f292f565882882db8966d535a997e8ec`.
The source error was 5.0822e-21 J, closure was 4.8443e-15 J and CG still
took 246 iterations. [Science row](ordinary-linux-science.csv) and
[four AB/BA pairs](ordinary-linux-pairs.csv): Xeon Platinum 8573C,
CPU 8, 768 MiB address-space limit, process wall time sampled with a
monotonic timer and child peak RSS via Linux wait4. Median time was
2.111 / 2.075 seconds and median RSS was 143,564 / 143,528 KiB
(before/after); no performance gain is inferred from the small
variation. All 659 Linux Release unit tests and 104 CTest groups
passed.
