# G2T10 — genuine 3D optical Berenger split-field PML

Exact published G2T09 parent 47acc61e030562e4b451c4f39bbc80641fbfaed8,
tree 67adaf46499a03e93d084e02de7ab20185bd2340. Local reconstructed parent
tree and five fetched GitHub changed blob IDs verified, no remote writes.
Simulation-only, homogeneous positive isotropic lossless nondispersive
nonmagnetic dielectric in a Cartesian box, matched directional electric
and magnetic damping. The native method is a **real split-field PML**:
12 component arrays, staggered coefficient locations, polynomial collars
on any axis, all-axis corner overlaps, explicit full 3D CFL and local
peak-rate*dt<=2 bound. Periodic backing beyond the collars is explicit;
not CPML, PEC backing, infinite-domain guarantee, inhomogeneous interfaces,
dispersive or lossy material model, arbitrary devices or hardware.
Native API separate from previous 1D and periodic 3D solvers.
Raw native and independent numeric verification, not physical validation.

## Numerical scope
Berenger split components E_ab/E_ac and G_ab/G_ac along two transverse
derivatives; matched directional relaxation sigma for both fields,
centered damping factors and original Yee staggered curl differences.
Continuous mode complex stretch and discrete update derived in native docs.
The lossless zero-damping limit agrees with previous periodic Yee within
roundoff. Maintain all twelve arrays across restarts. Instantaneous
positive energy proxy (sum epsilon E_total²+G_total_half² times V/2)
is not exact modified energy or absorbed power; bounded observed split
magnitudes and finite-time numerical attenuation do not prove unconditional
long-time stability or PML perfection.

## Verification
12 native matched split/undamped/restart tests covering different grid
shapes, epsilon and C; 9 edge checks; pristine parent compile-red.
Original native 3D periodic 108 modes/11 edge checks and 1D periodic
27/20 and open 180/13 controls pass direct O2/O1. Actual repository CMake
Release builds full core and all four FDTD targets; CTest4/4.
Original G2T09 48 full-vector+18 arbitrary-state native science configurations
replayed exactly (CSV/VTK hashes unchanged).
Five actual clean candidate passes (O2/O1 twice each, independent fresh
applied patch) bit-identical science CSV/VTK: 39 configs/run, 195 total,
8492 packet steps +1000 corner steps +444 arbitrary-state steps=9936/run,
49,680 total. 29,781,120 pulse+corner cell-time steps/run,
148,905,600 over five passes, excluding dense cases.

24 normal/oblique incoming packets, 600nm axial spatial carrier,
8/12/16 axial points per wavelength, C=.6/.85, eps2.25, collar
1/2 wavelengths thick, rate*dt=.8, cubic grading. Oblique uses
periodic transverse plane wave with fixed y-mode and 2λ period;
not a device scattering calculation. Exact physically split Fourier mode
initialization. Compare outgoing discrete reference in undamped interior
before and after interaction; the difference-energy ratio is not pure
reflected power because it also includes other small finite-grid differences.
Maximum early weighted RMS2.024e−5; peak split growth <=1.0371x.
At coarse 8ppw, worst per collar/C sweep normal difference-energy fraction
2.026e−6→1.391e−9, oblique4.309e−5→1.369e−9 for 1→2λ
(about 31,484x lower oblique error metric for these cases, not a general guarantee).
Fine 16ppw 2λ normal1.386e−9 and oblique6.495e−10.
Slow oblique spectral tail has genuine outgoing-reference residual about
1e−4 in interior at final time; do not confuse this residual with reflection.
Native data contain 12,960 line sample rows and 288 time-history rows/pass.
Independent NumPy analytic initial line max1.45e−15, analytic reference
energy max absolute disagreement4.44e−16; selected eight full split
packet replay (both incidence directions, coarse/fine, both CFL and
collar widths) max field discrepancy3.55e−15.

All-axis corner 24³, 3D localized physically split Fourier packet:
0/4/6 cells in each collar, C=.7, rate*dt=.65. Undamped control proxy
~1 at200 steps, 6-cell collar total proxy3.391e−6 at80 steps,
1.052e−9 at600; interior relative proxy5.179e−11 at600. Peak split
0.555512 vs initial0.524977, no later growth observed. Independent full
600-step NumPy corner replay verifies all 82,944 native VTK staggered
scalar samples; max difference3.17e−16, history difference2.78e−16.
Coordinates are common index anchors, actual E/G offsets documented.

Twelve arbitrary initial split-state configurations (two nonsymmetric
small 3D grids, three CFL values, two damping strengths, all-axis
collars), 37 steps each, independently vectorized update: 8928 final
split scalar values, max discrepancy7.16e−14, proxy relative6.52e−16,
peak diff2.14e−14. No universal stability or exact energy monotonicity
claim. 3 plots visually inspected.

Observed native solve timed pulse+corner 29.781M cell-time steps/run:
O2 7.655/7.291s (3.89/4.08M cell-time/s), O1 8.934/8.722s
(3.33/3.41M/s), fresh O2 7.493s. Whole process RSS8064 KiB (final
clean runs). Compiler bounded stack1072B for native O2 update.
12 split raw result arrays at max 24³ grid 1,327,104 bytes, input copy
separate; axis coefficient vectors O(Nx+Ny+Nz). Timings busy shared host,
not speed guarantees.

## Replay
On exact published public G2T09 checkout:
```sh
git -C /path/to/toxal apply "$PWD/candidate.patch"
bash run.sh /path/to/toxal build-O2 O2
bash run.sh /path/to/toxal build-O1 O1
OPENBLAS_NUM_THREADS=1 python oracle.py build-O2/run1 analysis
MPLCONFIGDIR=/tmp/g2t10-mpl python plots.py .
```
Actual repo CMake targets toxal_optical_fdtd_pml_3d_tests,
toxal_optical_fdtd_3d_tests, toxal_optical_fdtd_1d_tests,
toxal_optical_fdtd_open_1d_tests. Scoped CTest4/4, not a full-suite claim.
Native source and tests, exact patch, reproducible driver, independent
oracle, raw one-pass fields, VTK, timing, plots, hashes and logs included.
