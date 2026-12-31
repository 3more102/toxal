# Physical projected pencil for sparse Maxwell cavity eigenmodes
The native bounded shift-invert Krylov basis is still generated using
(K+sM)^−1 M and the PEC discrete-gradient complement. Extraction now solves
the original projected physical generalized pencil QᵀKQ v=λ QᵀMQ v,
instead of subtracting the shift from the inverse projected eigenvalue.
For large allowed shifts, subtraction was poorly conditioned and compressed
the shifted spectral gaps, and orthogonal subtraction could amplify tiny
gradient leakage into spurious normalized directions. The small residual
is now reprojected into the gradient complement and reorthogonalized
before mass normalization. Both projected matrices are explicitly symmetric;
the mass projection does not assume perfect finite-precision orthogonality.

The original sparse matrices, shift options, topology, and physical residual
certification remain unchanged. A bounded insufficient subspace still reports
nonconvergence; this patch is not an unrestricted large-shift or convergence
guarantee, does not create new ports/PML, and does not certify materials or
physical devices. It removes the stored inverse-operator mass vectors but
does compute the bounded dense physical projected matrices and reprojects
residuals; timing is a trade-off, not a universal speedup claim.

## Reproduce
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF
    cmake --build build
    c++ -O2 -std=c++20 -Iinclude verification/benchmark_maxwell_physical_ritz_3d.cpp build/libtoxal_core.a -o cavity-ritz-bench
    ./cavity-ritz-bench results
    python verification/verify_maxwell_physical_ritz_3d.py results reference.csv

Synthetic passive lossless PEC benchmark boxes and positive dielectric models
test high shifts (up to 1e8 relative shift scale), modal residual, M-orthogonality,
topological gradient projection and sparse/full reference matrix agreement.
The independent SciPy generalized eigensolver tests the actual discrete
pencil reconstructed from affine tetrahedral basis moments, not a claimed
exact continuum eigenvalue. The benchmark is simulation only.
