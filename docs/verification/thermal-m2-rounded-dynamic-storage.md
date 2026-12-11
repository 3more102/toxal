# Adaptive CN with rounded absolute time and changing heat capacity

The 3D model advances three 5 s steps in an insulated box
(1 x 0.5 x 0.25 m). Time is parameterized by the elapsed seconds s.
Relative to the manufactured reference, let the uniform temperature
be T(s)=2+s and the capacity be C(x,s)=(1+2x)(1+s/4). The interior source
required by the conservative storage equation is
q(x,s)=(1+2x)(1.5+s/2). The conductor has positive constant conductivity,
but the exact uniform temperature implies zero conductive flux. The test
validates storage/source integration; it does not validate a conductivity law.

The spatial integral of (1+2x) is 0.25 m³. Independent stored heat at
s=0,5,10,15 is therefore 0.5, 3.9375, 10.5 and 20.1875 J. Integrating
the linear source in time gives step inputs 3.4375, 6.5625 and 9.6875 J.
These analytical quantities do not rely on a fixed-step solver output.

Ordinary time starts at zero; rounded time starts at binary64 2^52 s.
The midpoint spans are 2+3, 3+2, then 2+3 s in the rounded fixture.
Every published field, separately recomputed source energy, and directly
computed heat content are checked on both clocks. At s=15, a separate
negative-capacity fixture must throw while leaving exactly the initial
frame and accepted s=5 and s=10 fields. Its latest field fingerprint must
match the independently successful normal case.

## Reproduce on Linux

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build --target toxal_core
c++ -DNDEBUG -O3 -std=c++20 -Iinclude \
  verification/experiments/verify_adaptive_rounded_dynamic_storage_3d.cpp \
  build/libtoxal_core.a -o storage-clock
for size in 16 32; do
  for mode in ordinary rounded; do
    (ulimit -v 786432; taskset -c 8 ./storage-clock "$size" "$mode") > "$size-$mode.csv"
  done
done
(ulimit -v 786432; taskset -c 8 ./storage-clock 32 rounded) > repeat.csv
cmp 32-rounded.csv repeat.csv
(ulimit -v 786432; taskset -c 8 ./storage-clock 32 invalid-end) > invalid-end.csv
awk -F, 'FNR==NR && $4==10 {prefix=$9} FNR!=NR {if ($4!=10 || $5!=prefix) exit 1}' \
  32-rounded.csv invalid-end.csv
```

Use an available CPU rather than assuming CPU 8 is allowed on every host.
Each successful case outputs separate stderr metrics: solver elapsed
seconds, peak resident KiB and peak virtual KiB. This is a three-step
validation, not a throughput/endurance or competitor claim.

## Measured evidence

Linux x86-64, GCC 14.2 Release, Xeon Platinum 8573C, CPU 8. All cases
ran under a 768 MiB virtual cap. The larger case has 196,608 tetrahedra
and 35,937 free degrees of freedom; the smaller has 24,576 and 4,913.
Both cases reached 20.1875 J of stored heat within 5.1e-14 J; adding
this tolerance does not raise the witness's formal 1e-8 gates.
The largest rounded case had maximum field error 4.065e-11 K and an
absolute per-step residual at most 2.221e-15 J. Peak RSS was 91,004 KiB
and measured solver times were 2.4056 and 2.3204 seconds on independent
processes (not comparative performance). The larger ordinary control
took 2.0448 s and 95,224 KiB peak RSS. The largest field error across
all cases was 1.887e-10 K.

The rounded results and replay had byte-identical numerical rows:
`57c5ea50a8e8304ca55411ca2604830925d73041f2414236e5df7dfe3dfbca90`.
The invalid final capacity threw, with the s=10 field matching the
successful prefix fingerprint `25409b64dfa1bf04` and no s=15 field
published. See the [measured records](thermal-m2-rounded-dynamic-storage.csv).
No kernel was changed, and native Windows remains unmeasured.
