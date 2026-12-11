# Native v2 restart on a time-varying thermal tensor

The fixed-step transient entry point now has an independent-process
verification witness using the [same manufactured time/space thermal
tensor](THERMAL_M2_TRANSIENT_PHASE_PROFILE.md). The shared fixture
prescribes temperature at (x=0), with time-varying Robin film at
(x=1) and Neumann data on four faces. Its conductivity, heat capacity,
source, and boundary values change with physical time. The solver uses
six fixed 0.25 s Crank–Nicolson steps, IC(0), and the same numerical
tolerances throughout. This does not implement or test adaptive restart.

The driver performs four separate native process runs at each size:
1. Solve all six steps; atomically save a checksummed native v2
   checkpoint after accepted step three (physical time 0.75 s).
2. Construct the same problem anew in a fresh process, require the v2
   CRC before returning the saved state, then resume from that physical
   time. Require the resumed initial field fingerprint to match the saved
   frame; compare all three subsequent binary temperature arrays and
   hexadecimal energy ledgers byte-for-byte against the uninterrupted run.
3. Change one hexadecimal CRC digit in a separate copy. The load must
   fail with the CRC mismatch, before a field witness can be opened or
   the solve begins.
4. Restore the valid checkpoint but give the resumed solver a
   one-iteration limit. Only the projected initial field may be observed;
   the failed solve must emit no accepted field or ledger. SHA-256
   verifies that the original checkpoint was not changed by either control.

Temperature and energy are independently checked at every accepted step.
The binary comparison is within the same architecture/build; it is not
a native-field interchange format claim. The v2 file checks mesh, stored
time and temperature, not the identity of the caller's physics or solver
options; those must be recreated consistently. CRC detects accidental
corruption, not authenticity. The atomic helper does not promise
power-loss durability.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_TESTS=ON
cmake --build build --target toxal_tensor_checkpoint_restart
ctest --test-dir build -R '^toxal_tensor_checkpoint_restart$' --output-on-failure
(ulimit -v 1048576; taskset -c 8 python3 \
    verification/experiments/check_tensor_checkpoint_restart.py \
    ./build/toxal_tensor_checkpoint_restart 48)
```

Choose a CPU inside the affinity mask. The temporary artifacts are local
and automatically removed by the driver. The full timer includes the
checkpoint write/validation and binary witness work but excludes mesh
creation. The replay solver timer excludes restoration, which is measured
separately. These are short verification timings, not an endurance result.

## Measured result

Linux GCC 14.2 Release, Intel Xeon Platinum 8370C, pinned CPU 8,
1 GiB address-space cap. The 196,608-tetrahedron run (34,848 free
DOF) restored 862,488 exact bytes across three fields, and the two
663,552-tetrahedron runs (115,248 free DOF) each restored 2,823,576
exact bytes across three fields. In each case the complete hexadecimal
energy suffix matched byte-for-byte. Both negative controls passed
on all three runs. The larger version-2 checkpoint was 23,637,429 bytes,
with identical SHA-256 across both repetitions. Its maximum
analytical field error across the full solve was 5.43e-12 K and its
largest combined independent energy and balance defect was 5.27e-12 J.

For the larger test, native verification and load took 0.546–0.743 s,
and replay solve took 7.175–10.106 s with 272,580–272,648 KiB peak
resident memory. The six-step uninterrupted case, including the save,
took 13.742–18.293 s with 314,080–314,084 KiB peak RSS. The save/verify
portion took 1.316–1.735 s. These intervals are descriptive only.
Raw timings and [run evidence](../../docs/verification/thermal-m2-tensor-restart/runs.csv)
are separate from the [hexadecimal energy witness](../../docs/verification/thermal-m2-tensor-restart/energy-witness.csv).

The shared-fixture extraction left the earlier 196,608-element default
adaptive numeric witness unchanged (SHA-256
`c92088892682ee6f9bd49288854e4fa554ca99b6f86367fc61a27f99518c237c`).
Linux passed 662 unit tests and 124 CTest groups. No production kernels,
defaults, adaptive restart, Windows, endurance or vendor check changed.

## Optional fixed-experiment identity check

The driver now uses a versioned SHA-256 sidecar before a positive restart.
The sidecar binds the exact executable (which hardcodes the manufactured
physics and solver settings), the user-selected grid, and the saved native
v2 file. After this guard succeeds, the native solver still verifies the
v2 CRC and mesh. This closes an experimental replay gap without changing
the native format. Changing a binary by rebuilding it intentionally
invalidates its saved sidecar even if its calculations would agree.
Use absolute paths and an exclusive experiment directory:

```sh
witness="$PWD/build/toxal_tensor_checkpoint_restart"
run=verification/experiments/tensor_restart_manifest.py
python3 "$run" "$witness" 16 full   case.v2 all.bin    case.identity.json
python3 "$run" "$witness" 16 resume case.v2 suffix.bin case.identity.json
```

Run with trusted inputs and no concurrent writers or file replacement.
This is a fail-closed reproducibility guard, not an authenticity check,
power-loss guarantee or a production checkpoint contract. It does not
capture shared-library, operating-system or hardware identities. The
negative-test driver still exercises the native CRC failure and native
nonconvergence independently of the guard.

The guard also rejects a different grid, changed executable bytes,
corrupted checkpoint, extra manifest bytes, oversized manifest, missing
manifest, missing checkpoint and attempted overwrites of the checkpoint or replay. None of those
controls may create a field witness or change the original sidecar.

On the same Linux GCC 14.2/8370C setup (CPU 8, 1 GiB virtual cap),
identity verification took 5.91 ms and 22.91 ms respectively for 196,608
and 663,552 tetrahedra. One measurement per size, with the file pages
already available after the full run; not a cold-disk or throughput
benchmark. All nine guard controls failed closed at both sizes. The v2
checkpoint SHA-256 and the complete numeric replay witness matched the
previous native-only test, and the three resumed fields still matched
their corresponding uninterrupted fields byte for byte. See the
[measured guard runs](../../docs/verification/thermal-m2-tensor-restart/manifest-runs.csv).
The fresh Release validation passed 662 unit tests and 124 CTest groups.
