# Nonaffine transient convergence with a space-time tensor

The unit-cube, isotropic-grid P1 test changes the affine witness to
(T=2+x^2+2y+3z+t/4). It keeps a symmetric, strictly diagonally dominant
conductivity: diagonal ([4+x(1+t/4),3,2]) and off-diagonal entries
([K_{xy},K_{xz},K_{yz}]=[.5+x/4,-.25,.375]). Volumetric heat capacity is
(C=1+t/4). The manufactured source is `d(CT)/dt - div(K grad(T))`, with
`div(K grad(T)) = 8.5 + 4x(1+t/4)`. A degree-three volume rule integrates the
quadratic source against P1 tests. Prescribe the exact Dirichlet face at x=0,
a time-dependent film at x=1 for inward flux (10.75+t/2), and outward Neumann
flux `-n dot K grad(T)` on the other four faces. Those Neumann surfaces cancel
in the integrated budget. Exact total storage is ((1+t/4)(29/6+t/4)).

For an affine tetrahedron, the difference between the P1 numerical
temperature and the exact quadratic is expressed in barycentric coordinates
as `sum(lambda_i * delta_i) + sum_{i<j}(lambda_i lambda_j (x_i-x_j)^2)`.
Integrate its square using independent closed-form monomial moments:
`mean(product(lambda_i^a_i)) = 6 product(a_i!)/(3+sum(a_i))!`.
The claimed error is the continuous-domain L2 norm, not nodal RMS. The unit
cube mesh uses equal-volume tetrahedra; a general unstructured mesh audit
would need volume weighting. Final time is 1.5 s, using three accepted
0.5 s macrosteps and six accepted half solves. The step cap stays fixed to
isolate spatial convergence. This is not a time-refinement or endurance run.

Linux Release, GCC 14.2, Xeon Platinum 8573C. Across meshes of 384, 3,072,
24,576 and 196,608 tetrahedra, continuous L2 errors were 0.01260077,
0.00321961, 0.00081039 and 0.00020301 K. Observed refinement orders were
approximately 1.97, 1.99 and 2.00. The largest grid's maximum error in
stored heat over the three steps was 0.00023897 J and maximum numerical
energy closure residual was 4.44e-12 J. These measure different quantities;
a conservative discrete result still has a spatial error.
The maximum mismatch against independently integrated source energy was
below 9e-16 J on all four grids. Two separate largest-grid runs under a
1 GiB virtual cap returned byte-identical result rows (SHA-256
`93b72dc1a4b29cb6809c51da6a3e619ccc4083cecc0ea54fee47a6bfdd7173ff`).
Solver-only elapsed time was 8.257/6.940 s and peak process RSS was
140,380/140,376 KiB while other cores compiled code. These are descriptive
measurements, not speedup evidence. The CSV retains numerical measurements.

Run small-grid convergence and an optional larger measurement:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_TESTS=ON
cmake --build build --target toxal_adaptive_space_time_convergence
ctest --test-dir build -R '^toxal_adaptive_space_time_convergence$' --output-on-failure
(ulimit -v 1048576; taskset -c 8 ./build/toxal_adaptive_space_time_convergence 32)
```

Select an available CPU instead of 8 if needed. Solver-only elapsed time
and Linux peak process RSS go to stderr. No commercial baseline, native
Windows execution, nonlinear constitutive behavior, or general-mesh rate
is asserted.
