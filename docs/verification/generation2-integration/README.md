# Generation 2 integrated research review — first wave

This review tree combines ten independently verified public numerical features with the previously combined first-generation research tree (33ca9b61bcdc7a3c810facec5480679c52863a71). It contains native conservative identical-mesh electrothermal transfer, quadratic 1D FEM condensation, energy-weighted adaptive residuals, shifted IC0, true-residual GMRES restart, bounded deterministic CPU CSR matvec, 1D open optical FDTD, 3D periodic Yee, 3D split-field optical PML and fixed-mesh waveguide subspace tracking. Each standalone feature retains its individual limitations; no hardware, fabrication, GPU or general physical certification is implied.

The combined source was configured with CMake Release, C++20, tests ON and examples OFF. All 271 Ninja build steps completed, then **134/134 CTest targets passed** (192.07 s observed in the shared environment). The existing test suite was executed, not replaced with a subset. Numerical reference scripts for the three FDTD lanes are included under `verification/experiments/optical_fdtd_*`. Each independently scoped experiment can be replayed with its local README. Compiler warning output from the full build was retained; passing tests are not a proof of every numerical case or interface.

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_TESTS=ON -DTOXAL_BUILD_EXAMPLES=OFF
cmake --build build
ctest --test-dir build --output-on-failure
```

The other Generation 2 research features are not yet integrated into this first wave. The verified public main is unchanged; this separate review tree does not assert production signoff.
