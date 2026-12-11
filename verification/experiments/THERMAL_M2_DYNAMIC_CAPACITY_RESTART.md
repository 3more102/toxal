# Native restart with higher-order dynamic thermal storage

The opt-in cubic capacity rule is exercised by a second native restart
executable. It reuses the distorted-cube independent recipe with
`T=2+x+t`, spatially affine `C(x,y,t)` at each fixed endpoint,
varying `K(t)`, and prescribed Neumann fluxes. The first process advances
six fixed Crank–Nicolson steps of 0.25 s and writes native checksummed v2
after step three. A fresh process reconstructs the same problem, loads
the saved field, and advances the remaining three steps.

The harness compares the three raw temperature arrays byte for byte and
compares the complete hexadecimal energy/field diagnostic suffix. It also
checks the restored initial field fingerprint against the matching
uninterrupted step. Both processes check the independent manufactured
temperature and integrated energy ledger.

The native format does **not** serialize material callbacks, time schemes
or solver settings. The experiment therefore builds the cubic-capacity
and prior tensor recipes into different executables and uses the existing
sidecar to bind the executable, grid and checkpoint hash before launching
a replay. This is a reproducibility guard in a trusted run directory,
not a signed checkpoint format. The harness rejects a different recipe
executable, changed grid, wrong/missing/oversized sidecar, changed executable
bytes, corrupt checkpoint and existing outputs. A direct corrupted CRC and
a forced one-iteration nonconvergence cannot publish an accepted frame;
the original v2 artifact remains unchanged.

```sh
cmake --build build --target toxal_dynamic_capacity_checkpoint_restart toxal_tensor_checkpoint_restart
ctest --test-dir build -R '^toxal_dynamic_capacity_checkpoint_restart$' --output-on-failure
python verification/experiments/check_tensor_checkpoint_restart.py \
    build/toxal_dynamic_capacity_checkpoint_restart 48 build/toxal_tensor_checkpoint_restart
```

## Linux measurements

GCC 14.2 Release on AMD EPYC 9V74, affinity CPUs 0–7, with a 1 GiB
virtual-address-space limit. At 196,608 tets / 35,937 free DOFs, the
three-frame replay matched all 862,488 bytes. At 663,552 tets / 117,649
free DOFs, both independent runs reproduced the full checkpoint SHA-256
and analytical ledger. Each replay matched all 2,823,576 suffix bytes
and all ledger entries. The 24,984,762-byte checkpoint SHA-256 was
`25d24317983b0531633f80272aea5fc5a33d7a8353059c03df3217cc248acc67`.
Maximum temperature and energy errors were 2.58e-12 K and 3.56e-15 J.
Full native witness elapsed time was 6.70–7.10 s (including 0.83–0.92 s
checkpoint writing); fresh resume was 3.39–3.63 s, excluding the
0.35–0.36 s checkpoint read. Peak full-process RSS was below 300 MiB.

Ten sidecar/overwrite controls plus corrupted CRC and one-iteration
nonconvergence passed on both large-grid repetitions. Linux Release:
662 unit tests and 130 CTest groups passed. No new hour endurance,
Windows or vendor comparison. This milestone changes verification
fixtures and their build, not the production solver or checkpoint format.
See [run evidence](../../docs/verification/thermal-dynamic-capacity-restart/).
