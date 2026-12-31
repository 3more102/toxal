# G2T09 — six-component periodic 3D optical Yee Maxwell kernel
Based on exact published public predecessor G2T08 commit
0e02133c4bb604d7bba81dcc13f1b159c0d0cca7, tree
0fc4db2a2b13cf3445168a8772b96cb883aed4da. The tree was locally
reconstructed and all five changed remote blobs were fetched and
matched; local reconstructed commit identity is not GitHub commit ID.
No remote writes by worker. See source and docs for mathematical scope.

## Actual native solver
A separate optical_fdtd_3d.cpp/hpp entry point advances all six
staggered Yee field components on an anisotropically spaced periodic
Cartesian grid with one homogeneous finite positive dielectric
(nonmagnetic, lossless, isotropic, nondispersive). It uses exact
periodic indexing, strict three-axis CFL with margin, forward curl
and adjoint backward curl, positive modified-energy expression and
scaled electric flux and magnetic Gauss divergence. Arbitrary nonzero
divergence is invariant, not cleaned. Returned staggered state supports
exact restart. No material interface, external sources, 3D PML, lossy
or dispersive 3D media, antenna/device simulation, hardware or physical
validation claim. Previous periodic and open 1D native implementations
unchanged; separate source file.

## Native and independent numerical evidence
108 analytic native tests: 2 nonsymmetric grid shapes, 2 spacing sets,
3 positive permittivities, 3 Courant numbers and 3 signed/oblique modes,
all six field components, restart, conserved energy and Gauss constraints.
11 edge checks including near-CFL small positive-energy Nyquist case,
constant state, zero steps and shape/range/finite rejection. Pristine
parent API compile-red; actual source O2/O1 and replay green.
Original parent 1D periodic 27 modes/20 controls and open 180 modes/13
controls pass both compiler profiles; complete G2T08 pulse+dense original
120-config science CSV/VTK replay bit-identical.

Driver: 8³/16³/32³, cubic 600nm side or rectangular 600×900×1200nm volume;
eps1/2.25, C=.45/.9, modes (1,1,1) and (2,-1,1). 48 full-vector
simulations per pass, 1240 steps total, 24,683,520 cell-time steps.
Native computes full-grid RMS vs exact discrete and continuum phase
modes. Independent Python reconstructs eigenphase/polarizations and
staggering at 24,576 sampled grid anchors (147,456 scalar component
values); max errors E3.32e−15, G6.22e−15. Relative native energy
defect7.47e−16; maximum scaled Gauss divergence5.60e−15.
Complete 32³ VTK stores 196,608 actual component scalar samples at
their documented staggered offsets (not collocated vectors);
independent analytic max4.88e−15, 3072 direct CSV sample comparisons
exact and independently checked full-grid scaled Gauss maxima
4.96e−15(E flux) /3.25e−15(G). VTK coordinates are index anchors.

For common transverse diagonal mode, maximum relative dispersion
frequency error2.0623%→.5132%→.12816% (8→16→32³, 16.1x reduction).
Same-mode continuum-phase E RMS .05352→.003282, H .07806→.004889.
This isolates discrete phase dispersion at same sampling time and
polarization; it is not a physical device error claim.
Additionally 18 arbitrary-state native simulations (2×2×2,2×3×4,3×3×2,
eps1/2.25, C=.2/.7/.97; 37 steps each) independently reconstruct the dense
curl and its adjoint, matrix step, raw modified-energy identity and
pointwise nonzero divergence invariance, 1800 full scalar values:
max state4.996e−15, energy relative4.33e−16, pointwise scaled Gauss
change4.11e−15. 66 native configurations per pass, 1906 total steps.
Independent clean O2/O1 compiler builds each repeated twice and fresh
patch independently built: five science outputs identical byte-for-byte,
330 actual configs/9530 steps total, 123,417,600 mode cell-time steps.
Not independent physical samples.

Measured native solve total for 48 mode cases per run:
O2 9.505/2.524s (2.60/9.78M cell-time steps/s), O1 7.812/5.466s
(3.16/4.52M/s), fresh O2 3.637s (6.79M/s). Busy shared host and
sampled profiles; no broad speed guarantee. Whole-process run1 RSS
8064 KiB O2/O1; compile reports 720 byte bounded solver stack O2.
Six result vectors at largest 32³ contain 1,572,864 raw bytes; caller
initial state storage separate, O(N) work memory, O(N*steps) update.
Three plots visually reviewed, raw science and timing included.

## Replay
On exact public G2T08 commit checkout:
```sh
git -C /path/to/toxal apply "$PWD/candidate.patch"
bash run.sh /path/to/toxal build-O2 O2
bash run.sh /path/to/toxal build-O1 O1
python oracle.py build-O2/run1 analysis
python vtk_audit.py build-O2/run1
MPLCONFIGDIR=/tmp/g2t09-mpl python plots.py .
```
Native CMake targets toxal_optical_fdtd_3d_tests,
toxal_optical_fdtd_1d_tests and toxal_optical_fdtd_open_1d_tests.
The source/patch, scoped logs, raw one-pass science, all replay hashes,
independent oracle, VTK field and plots are preserved. No full repository
test-suite, external measurement or hardware claim.

Actual repository CMake Release full core and all three named
FDTD targets built successfully with examples disabled and FMA IC0
disabled. Scoped CTest passed 3/3. No warnings from new 3D source/test
in this build; inherited 1D test conversion and unrelated native warnings
remain in log.
