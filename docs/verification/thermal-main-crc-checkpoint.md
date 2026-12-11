# Thermal checkpoint v2: detectable numerical corruption

The default writer still writes native v1. An explicit
`write_checksummed_transient_heat_checkpoint_3d` writes v2 with a numeric
CRC-64 trailer. The existing reader accepts both versions and always
verifies a v2 trailer before returning state; the new
`read_verified_transient_heat_checkpoint_3d` rejects v1, so callers can
make the check mandatory. Neither function authenticates a sender or
covers parameters or material callbacks that were never serialized.
CRC detects accidental corruption, not deliberate changes by a party
able to update the checksum.

## On-disk format

Version 2 uses the same text sections as v1, with version 2 in the
header and `crc64 XXXXXXXXXXXXXXXX` before the final `end` line. The
16-character checksum is CRC-64/ECMA-182: polynomial
`0x42F0E1EBA9EA3693`, initial and final XOR zero, non-reflected. Feed
eight little-endian bytes for each word, in order:

1. Version number 2, time, node count, then all node x/y/z coordinates.
2. Element count and four ordered node indices per tetrahedron.
3. Temperature count and all nodal temperatures in mesh order.

Integer words are uint64; floating values are their IEEE binary64
bits, including signed zero. Whitespace or decimal spellings that
parse to the same numerical payload do not change the CRC. Parsing
still checks mesh identity, finite values, section structure, size,
and trailing data. The writer continues to use bounded buffering.
File-level atomic replacement and crash durability are still the
caller's responsibility.

The independent unit check uses the standard CRC-64/ECMA test vector
`123456789 → 6c40df5f0b497347` to calibrate an external bitwise reference,
then a four-node checkpoint with expected trailer `02ecbf04171b668b`.
The tests verify v1 compatibility, strict v1 rejection, equivalent
decimal spelling, a finite edit, signed-zero changes, and malformed,
missing, or mismatched checksums.

## Large end-to-end result

On the 12,582,912-element capacity fixture, a 485,521,225-byte v1
checkpoint was transcoded to v2 and then back to *exactly* the original
v1 bytes. The v2 file was 485,521,248 bytes (+23), with trailer
`42c088aac21dcddf` and SHA-256
`642261ad015c021118093b0176f16333ffd85f460d2a2315556b81d5b0a6aff5`.
The strict reader performed a positive check under a 2,100 MiB
virtual address-space ceiling (11.25 s including mesh validation).
It rejected the unprotected v1 in strict mode, and rejected a
same-length finite edit to the final temperature without emitting
any loaded state.

One fresh solver step through the strict reader under a 5,500 MiB
virtual address-space cap reproduced all 34,347,024 bytes of the
original initial-and-resumed fields and the matching physical/CG
ledger row. Its trace SHA-256 was
`f7b799c62e41ef02574f9b8496adb1eeb2c138f8ead21971147ecba5d7481ef6`.
All 52 CTest groups (491 unit cases) passed.

Reproduce with a Release archive and the v1 file/trace/ledger from the
previous 12.58M replay:

```bash
verification/experiments/run_main_checkpoint_v2.sh BUILT_CHECKOUT V1_CHECKPOINT BASELINE_SUFFIX_TRACE BASELINE_SUFFIX_LEDGER NEW_OUTPUT_DIRECTORY
```
