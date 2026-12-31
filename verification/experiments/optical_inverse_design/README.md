# G2T12 — native passive transparent-stack inverse design

Exact public parent 3more102/toxal review commit
4fb27c9f09b0ed665d3190a391f41fe014cf5edc, tree
6bb46251c75b9f27cdb414ecf8e1dcaae7b7e28f. Four relevant GitHub blobs
matched local exact checkout. Separate independent branch patch,
no remote writes. Numerical illustrative passive isotropic transparent
dielectric optical films under normal incidence only; no material
fabrication, directed energy, antenna, hardware, measurements or
global optimum claim.

## Production method
Separate native API computes stable recursive complex amplitude
reflection and exact normalized thickness derivatives with O(Nlayers)
work/storage, differentiating the backward scattering-style cascade
and then propagating chain sensitivity forward. Native original
forward optics implementation unchanged. Zero-thickness analytic
limits included, finite guards and unresolved interface/phase rejection.
Native bounded objective minimizes weighted mean reflected power at
explicit wavelengths. Projected gradient with Armijo backtracking and
monotonic accepted objective, bounded step, feasible initial state,
projected KKT stationarity, truthful iteration cap/failed line search
status, cumulative evaluation count and accepted slope receipts.
It optimizes thickness only, not index/order, angle, polarization,
dispersion or manufacturing. See native documentation for derivation.

## Actual numerical validation
108 native analytic gradient vs existing forward central-difference
checks, zero-width directional derivative and bare substrate, exact
single-layer quarter-wave solution, active-bound KKT, fixed variable,
weighted gradient, monotonic accepted Armijo, forced failed-line-search
retains input and counts rejected evaluation, truthful cap, invalid
band cases. Pristine parent compile-red. Native tests direct clean
O2/O1 and exact fresh apply; original native Helmholtz, local power
audit and oblique Helmholtz tests also pass direct O2/O1. Actual native
CMake Release full core and named inverse-design and Helmholtz test
targets: scoped CTest2/2, not full repository suite.

18 broadband native runs: three fixed sequences (2,4,6 layers), two
bands450–750nm and500–700nm, three reproducible feasible starts.
Indices and thickness bounds explicit in data (25–200nm per layer).
Weighted training eleven sampled wavelengths; 10 interleaved held-out
wavelengths plus dense121-point uniform verification per case.
All 18 improve training, interleaved holdout, dense band means; 16
projected stationary at1e−8, two capped at500 iterations (not called
converged). Accepted iterations3521 and objective evaluations5586
per sweep. Every accepted directional derivative negative and Armijo
inequality validated with independent audit. Five candidate passes
(O2/O1 twice plus exact fresh) scientific summary/design/history/
spectrum byte-identical:90 configurations,17605 accepted iterations,
27930 optimizer objective evaluations (excluding benchmark and initial
report). Numerical benchmark checksums/FD errors also bit-identical
across five passes.

Independent 80-digit characteristic matrix propagation (not native
Möbius recurrence) validates 5112 initial/final spectral R,T pairs
per pass; max R discrepancy3.33e−16, T2.22e−15, R+T closure2.22e−15.
High-precision central derivative h=1e−20 normalized thickness on
144 weighted objective gradient values max disagreement8.88e−16;
objective5.55e−17, projected norm3.05e−16. All native bounds checked.
No physical material/certification claim.

Concrete case10: four-layer sequence, 500–700nm, same uniform50nm
initial design. Training mean R=.01370286→.000119004; independent
dense spectral mean .01398835→.000108069 (about129.4x lower),
held-out mean .01403003→.000104882 (about133.8x lower).
In percentage units dense 1.398835%→.0108069% reflection; no claim
of continuous-band exact bound. Wide band case7 dense .01203425→
.000366287 (32.85x). Case18 six-layer narrower band, high-reflectance
seed: train .16171467→.000298888 (~541x). Min/max train relative
reduction across all cases35.65–99.815%. Multiple initial seeds find
different local minima; no global optimum guarantee.

Native full-gradient cost comparison using 8,32,128,512 layers, 12
repeated evaluations vs central finite differences of original
native stack solver. Maximum absolute derivative comparison error
2.37e−10 (512 layers). Four-run median times for512: analytic
.002069s, FD .857516s (~415x ratio of medians; individual ratio
261–2872x on busy shared host with scheduling noise). The theoretical
work is O(N) analytic versus O(N²) central FD objective calls; timing
not a guaranteed speedup or same operation count per call.
Observed full process RSS8064 KiB; compile reported native public
gradient stack96B, optimizer544B; two complex N-vectors plus one
double gradient vector, O(N), and history O(accepted iterations).
Three plots visually reviewed, including capped cases and timing
ranges to avoid hiding unfavorable or noisy results.

## Reproduction
On an authenticated checkout of exact public parent:
```sh
git -C /path/to/toxal apply "$PWD/candidate.patch"
bash run.sh /path/to/toxal build-O2 O2
bash run.sh /path/to/toxal build-O1 O1
OPENBLAS_NUM_THREADS=1 python oracle.py build-O2/run1 analysis
MPLCONFIGDIR=/tmp/g2t12-mpl python plots.py .
```
Native CMake targets toxal_optical_inverse_design_tests and
toxal_optical_helmholtz_1d_tests. Scoped Release build and CTest2/2
verified again after final forced-rejection test. Native source,
patch, raw one-pass science, all run hashes/timing, independent
high-precision oracle and plotted evidence included.
