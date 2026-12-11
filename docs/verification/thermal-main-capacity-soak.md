# Conservative high-contrast transient soak and fresh-process replay

Built on the selected-row candidate, this workload uses the moving-reference
temperature (v=T-(300+2t)), includes the full conservative capacity
derivative in its manufactured source, and checks the signed weak reaction
and direct geometric wall heat exchange independently. The mesh has
6,291,456 tetrahedra, with 10⁸:1 conductivity contrast. The computation
takes ten Crank–Nicolson steps from 0.25 to 1.50 s, saving the frame at
1.00 s. The checkpoints store the exact **referenced** numeric state of
this PDE, not reconstructed absolute temperatures. Material laws, sources,
reference semantics, time stepping and solver options are all recreated by
the caller: none of them is certified by the native v1 file format.

The checkpoint writer streams to a staging file and renames after successful
close. This verifies same-filesystem replacement, not durability across
power loss. The fresh process loads the native text checkpoint and checks
four remaining steps against the uninterrupted run. The checker compares
every binary64 nodal value in those five frames (starting with the checkpoint
frame), and the physical, geometric and CG ledger entries at all four
evolved steps. The smaller 786,432-element smoke case takes four steps with
a split after two.

For the late capacity negative control, the fresh process uses the valid
checkpoint and trips the final volume quadrature sample of its first new
endpoint. It must reject the negative capacity and preserve **only** the
exact initial frame with an empty ledger. A separate negative control
removes 256 bytes from the same checkpoint and checks that no field or ledger
is produced. Neither experiment claims native v1 has an integrity checksum.

Run this with a Release archive and Python 3.11+:

```bash
verification/experiments/run_main_capacity_soak.sh BUILT_CHECKOUT NEW_OUTPUT_DIRECTORY huge
```

The large case takes minutes, not 30 minutes of real-time qualification.
The uninterrupted solver clock includes writing the checkpoint but not
mesh creation. The replay solver clock excludes checkpoint input reading
and both clocks include the independent observer and raw trace output.

## Results (Linux, GCC 14.2 Release)

- Uninterrupted 6.29M run: 10 steps, 3,195 CG iterations, 429.37 s, process
  peak RSS 3,697,372 KiB (about 3.53 GiB). Maximum nodal error was 7.49e-11 K,
  independent wall exchange error 1.52e-11 J, and discrete closure 2.27e-11 J.
- The 229,186,317-byte checkpoint SHA-256 was
  `cf10872bfb52502cbd9d64fbe73abfbab3b6d9b2e1f6f7162e2bc7dafc3abec2`.
  Fresh replay matched all 43,266,600 bytes of the field suffix and all four
  ledger rows exactly; 167.62 s and peak RSS 3,567,200 KiB (~3.40 GiB).
  The suffix SHA-256 was
  `ed358128d6a668815746ac1bc532c06ab7985c9870d4ea679daa0b86022c9ff0`.
- The capacity fault reached sample 25,165,824/25,165,824 and emitted only the
  matching 8,653,320-byte initial frame. The truncated checkpoint threw
  before the initial frame and never opened the ledger.
- The smoke configuration replayed its two evolved steps bit for bit, and its
  last of 3,145,728 capacity samples was rejected. A modified replay ledger
  was independently rejected by the verifier.
