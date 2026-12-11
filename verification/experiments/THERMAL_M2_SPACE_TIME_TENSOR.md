# Manufactured transient heat with a space-time tensor and mixed boundaries

This check uses an exact linear field in a unit cube, not a convergence-rate or
endurance benchmark. It exercises the linear adaptive solver's prescribed
space/time tensor, mixed faces and conservative time-dependent storage together.
It does not validate a temperature-dependent constitutive law.

For time t in [0,1.5], take T=2+x+2y+3z+t/4 and C=1+t/4. The symmetric
conductivity has diagonal [4+x(1+t/4),3,2] and entries
Kxy=.5+x/4, Kxz=-.25, Kyz=.375. Strict diagonal dominance and positive diagonal
give positive definiteness throughout. The first component of K grad(T) is
4.25+x(1.5+t/4); the others are 7.625+x/4 and 6.5. Hence the volumetric source
d(CT)/dt - div(K grad(T)) is -.75+x/4+y/2+3z/4-t/8.

On x=0 prescribe T; on x=1 use film coefficient 2+t and ambient chosen for
inward flux 5.75+t/4. The four transverse Neumann faces use outward flux
-n dot K grad(T); opposing pairs integrate to zero. Independent stored energy
is (1+t/4)(5+t/4). Each 0.5-second macro-step has exact source integral
-dt*t_mid/8, Robin energy dt*(5.75+t_mid/4), and Dirichlet energy -4.25*dt.
Crank–Nicolson integrates these linear endpoint powers exactly. All accepted
nodal fields and independent ledger terms must be within 1e-8 (K or J).
The defect-injection runs deliberately use relaxed temporal tolerance while
holding the source, exact field, and boundaries fixed.

Linux Release, GCC 14.2, Xeon Platinum 8573C, single pinned CPU, virtual
memory ceiling 1,048,576 KiB. The CSV records all accepted steps from three
correct grids (3,072 / 24,576 / 196,608 tetrahedra) and two negative controls.
Three macro-steps and six accepted half solves on each. Worst correct field
error 2.277e-12 K, worst independently checked energy error 3.279e-12 J.
At 3,072 tetrahedra freezing the temporal conductivity yields 0.02871 K final
error; removing the off-diagonal terms gives 0.28717 K. Both incorrect variants
still pass the solver's internal energy balance gate: closure alone does not
validate the physical problem. The 196,608-element CSV rows repeated byte
for byte (SHA-256 c92088892682ee6f9bd49288854e4fa554ca99b6f86367fc61a27f99518c237c).
The two largest exact-source runs took 5.567 / 5.430 seconds with peak RSS
140,424 / 140,376 KiB. Timings obtained during other build work are descriptive
only. No Windows
runtime, commercial solver comparison, or continuous hour is claimed.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_TESTS=ON
cmake --build build --target toxal_adaptive_space_time_tensor
ctest --test-dir build -R '^toxal_adaptive_space_time_tensor_' --output-on-failure
(ulimit -v 1048576; taskset -c 8 ./build/toxal_adaptive_space_time_tensor 32 full)
```

Select an available core instead of 8 where appropriate. The probe prints
solver elapsed seconds and, on Linux only, peak process RSS in KiB to stderr.
