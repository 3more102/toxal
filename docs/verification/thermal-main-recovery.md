# Solver checkpoint recovery

The cloud workspace reverted to local commit `593ea9d`. The original
tested 14:00/14:30 working trees, Git objects, and large raw fixtures
were absent. The sliced thermal-checkpoint CRC and compact, immutable
thermal IC(0) factors were reconstructed from the recorded work.
Their new production commits are `fee09a6` and `d1b0996`; the older
identifiers are historical evidence, not available objects in this
checkout.

The restored CRC keeps the v2 typed-wire checksum byte-for-byte. Its
unit uses an independent bitwise oracle on 34,820 prefixes. The
compact IC(0) factor narrows both lower-pattern offsets and columns
only when both limits safely fit, preserves the native fallback and
public layout, and shares the ordered double/FMA arithmetic. Two
unit cases check width boundaries and 17 solves against the native
factor. Linux Release passed 52/52 CTest groups and 504 unit cases.

## Reproduce the recovery check

```sh
verification/experiments/run_recovered_thermal.sh \
  STATIC_OWNER_CHECKOUT RECOVERED_CHECKOUT NEW_OUTPUT_DIRECTORY
```

The previous checkout should be `593ea9d`; both archives must be
built in Release. The check reproduces a native v2 verified restart
and old-reader/old-writer byte stability at 786,432 cells. It also
compares a full capped 20,447,232-cell run with the prior recorded
SHA-256, and independently validates temperature, wall flux, CG and
energy gates. Linux virtual limits are not a RAM limit.

The *historical* 18.87M strict-restart checkpoint was 759,811,325 B,
CRC `203af065478f11ef`, and SHA-256
`48b164dc0a949f922aaac8571e1a722eda1cb7e1952f9ffd5b5d3e8d537a6282`.
The resumed field suffix hash was
`d445eb05c9431216c8227f64c2cfaa1672f944effdf502b9291e98be456e9958`.
Those large raw files are not present in the recovered checkout or
included in the backup. To regenerate them, compile the witness with
`-DTOXAL_WITNESS_CHECKPOINT_V2`, run
`100000000 moving stretch out.trace 2 --save-v2 state.chk out.ledger 1`,
then run
`100000000 moving stretch resume.trace 1 --resume-v2 state.chk resume.ledger`.
The final field suffix and energy/CG row should match the uninterrupted
run exactly.

## New recovery evidence

The reconstructed build repeated the 20,447,232-cell Linux solve at
8,000 MiB virtual space. The complete 83,471,256-byte field trace again
hashed to `70fa441c3bbe770c3746fbb618c5677ecb13279f748c11fc1718f03f0d44102e`.
Its 1,023 iterations, 2.39e-11 K field error, 4.07e-11 J independent
wall-energy error and 3.74e-11 J energy closure matched the prior run.
It used 7,778,976 KiB peak RSS and 7,900,500 KiB virtual, and took 489.06
solver seconds. At 786,432 tetrahedra the rebuilt native v2 writer made
a file with SHA-256
`b939a80232b8e2ea10b289b34d1b68663f2c8301b384f050b9427e7fe5e0fe83`.
A prior reader/writer reproduced those bytes exactly, and strict
restart matched both resumed fields and the expected energy/CG row.

## Iteration-limit diagnostic follow-up

CG now reports the freshly computed norm of `b-A*x` for an
iteration-limited result and avoids computing a search direction
that cannot be used. Successful solves retain the existing two-gate
convergence rule and accepted-state behavior. The focused 2×2 test
distinguishes the prior recurrence norm `0x1.39203f26d5a59p-6` from the
actual returned-solution norm `0x1.39203f26d5a76p-6`. The new result
reports the latter exactly and remains nonconverged.

The 786,432-cell successful thermal trace and energy/CG ledger
were unchanged. With `TOXAL_CG_ITERATION_CAP=1` the same fixture
reported iteration exhaustion and published only the exact initial
field, with no evolved field or new diagnostic row. The final
build passed 52/52 CTest groups and 505 unit cases.
