# Generation 6 integrated research wave 1 (T01–T08)

Integrated on G5 final RC commit 08aae375e48a6d0670ab321c569e83158b7f2987 (tree 606c66252f91eb6b6ad0c221abe626dbc989ff17). Individual public feature commits:

| Track | Scope | Commit |
|---|---|---|
| T01 | CSR goal certificate | d6ccb388e17891af20023afc93598f05f8a48b59 |
| T02 | Scheduled driven passive graph | 56c92244481fd954e114e7e7ba1c6cca57f42017 |
| T03 | Grounded graph Kron reduction | 43f6db28ec918550543a462d558019df4881ed20 |
| T04 | Adaptive CSR goal correction | d30f34f06289f248bc6eabe561479918b259c690 |
| T05 | Primal/adjoint graph sensitivity | 42e6ec30af09bbad967bfcb5686c8775b7e67da3 |
| T06 | Simultaneous passive graph box certificate | 6c85c02f1d90031dffe6d00310898a698f2f0470 |
| T07 | Adaptive complete-cover graph boxes | 3277bbd6567cb7c5adb4178e0a7f72924593a089 |
| T08 | Correlated CSR block response | eec06b757af855f9158d5c742d0d5f538de07bf5 |

The 1,709 exact baseline file blobs were checked. Individual feature paths are integrated byte-for-byte, except intentional additive CMake registration and the two Kron files superseded by their exact T05 versions. The eight modules are registered in the standard library/test build.

## Integrated scoped verification

One common native static library is used per build (O1/O2). Both executed 129/129 scoped regression tests plus 2/2 explicit cross-module interaction tests, and all eight native research drivers with independent references. The 21 scientific CSV files are identical between builds and match the individual qualified track reference hashes. The expected hash manifest is provided for reproducibility. The graph Kron gate additionally repeats 48 independent exact rational reference solves. The interaction tests exercise the same graph through Kron, sensitivity, CSR scalar/block goal certificates, scheduled transient equilibrium, and linear box/partition certificates.

```bash
bash verification/ci/generation6_wave1.sh . /tmp/g6w1-O1 O1
bash verification/ci/generation6_wave1.sh . /tmp/g6w1-O2 O2
bash verification/ci/generation6_wave1_compare.sh /tmp/g6w1-O1 /tmp/g6w1-O2
```

C++20 compiler, Python/NumPy/SciPy and mpmath are required. Scientific limits remain those documented by each track: finite mathematical model only, explicit abstention for unavailable certificates, no physical, device, continuum or fabrication claim, and no general speedup claim. An exact rank or residual sign is not a noisy physical confidence interval.

## Full clean build

A clean CMake Release build completed all 559 actions and passed 218/218 CTest entries. The aggregate native test executable independently executed 952/952 tests. Scoped O1/O2 independently replayed all scientific hashes and cross-module tests as described above. Inherited compiler warnings are not claimed resolved.
