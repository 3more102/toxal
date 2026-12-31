# G3T15 — native bounded grouped thermal conductivity inference

Exact public integrated G2 source 3more102/toxal
review/generation2-all20-integrated-20261231,
commit 5a0fc07bf81ccd755e3569d13e3f9ad79a23277b,
tree 8d95ed4b6c79b7951832eac78a4495347246a8ca.
Apply feature.patch. No remote writes. Distinct from existing fixed linear
adjoint (G2T13) and volume-constrained layout optimization (G2T14): this
recovers grouped positive conductivities from multiple weighted state
observations with explicit prior penalty, not linear objective layout.

Native P1 direct states form observation residual weights. The existing
cellwise P1 adjoint then computes a group gradient using its shared
primal/adjoint stiffness and native solver; one direct + one sensitivity
call (two linear solves) per experiment on accepted data. Rejected line
search evaluates direct states only. Direct/adjoint primal observation
consistency explicitly checked. Continuous positive box projection and
Armijo strict descent, bounded BB1 secant step; records all trial values,
local projected residual and stop reason. No global optimum or unique
identification guarantee. Synthetic observations only; no physical sensor,
patient information or hardware.

Fixtures: 1 x .5 x .5m ideal two-layer conduction coupon, axial4/8/12
transverse half counts (96/768/2592 tetrahedra); conductivity truth2,6,
bounds .8..8, prior3,3. State0 left300 right310K source0; state1 both300K
source20; exact synthetic piecewise analytic temperature at interior
centerline nodes. Holdout entirely separate left305 right315K source10.
Noise modes add deterministic .025 sin(11x+state) K deviations, not measured
noise. Regularization mode lambda=.01. Rank-deficiency control fits
source-free state only at initial1.5,4.5 (same ratio, different scale).

- 21/21 original native tests; new header compile-red before feature.
  Candidate25/25 O2 and fresh O1 including old sensitivity/layout.
- 6 fit cases per pass, actual native1207 direct solves +619 sensitivity
  calls (1238 linear solves), total2445 model linear solves in fits.
  Additional 165 native linear solves for 30 finite-difference sensitivity
  evaluations (5 per case for each state, three linear solves per
  evaluation) and6 holdout solves =2616 actual solves per pass, 5232
  across two retained passes, excluding native unit-test solves.
- Independent 6 fit/holdout cases,604 trial objective checks,12 analytic
  group forward-derivative / central-FD probes per pass, independent
  weighted observation Jacobian SVD. Max independent trial objective
  difference4.8203e-10, direct derivative vs native adjoint7.9255e-11,
  central FD vs adjoint2.5823e-8. All accepted trial objectives strictly
  decrease and bounds obeyed.
- Clean n12 k=[2.00000000474065,5.99999999045950], projected local stop,
  independent weighted singular values2.01734,.26856 (rank2).
  Clean n8 k=[1.99999999981,5.99999999960], native holdout RMS6.16e-11K;
  numeric precision, not measurement accuracy. Refinement changes number
  of observations, so no parameter convergence rate claimed.
- Source-free rank1 counterexample: k=[1.5,4.5] stationary, near-zero
  objective, smallest weighted singular value1.2555e-13; truth[2,6],
  held-out source state RMS0.077695K. Absolute conductivity not determined
  by this one source-free state. Shows local stationarity != identifiability.
- Declared noisy n8 unregularized k=[2.00581147,6.01331305], line-search
  failure stop at projected residual2.469e-6 (not stationary); regularized
  k=[2.00283236,6.00336033], projected stop8.068e-7.
  Max parameter error .013313→.003360 (74.76% lower), independent holdout
  RMS .00127717→.00108668 K (14.91% lower). This specific synthetic
  regularization result is not guaranteed for different priors/noise.
- Measured O2 clean n12 10.011s, peak tracked allocation1,550,680B
  (excludes fixture, allocator overhead, RSS); clean n8 .979s,
  474,312B; noisy reg n8 .512s,474,024B. Shared CPU loads and fit
  iteration counts vary; no universal timing or memory guarantee.

Reproduce:
  ./build.sh /path/to/exact-patched-checkout build O2
  build/native-tests
  build/benchmark raw
  OPENBLAS_NUM_THREADS=1 python oracle.py raw
  MPLBACKEND=Agg python plots.py raw plots
CMake registrations authored; direct native C++20 compiler verified. No
hardware, medical, manufacturing, all-material or physical certification.

Both final O2 and independently cloned O1 native builds passed all25 tests.
All ten deterministic native and independent oracle CSV files are
byte-identical across optimization modes. Fresh O1 measured clean n12
3.887s, peak same1,550,680B; noisy reg n8 1.623s, peak unchanged.
