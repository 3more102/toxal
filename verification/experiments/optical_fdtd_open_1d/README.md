# G2T08 — passive finite-interval optical Yee impedance termination
Based on exact published public T07 commit f7fbcad2f31293602e8269d3e2a2b3f8c3ee4490
on 3more102/toxal, branch review/case106-optical-fdtd-1d-20261231. Reconstructed
tree f4271115b0a23872d24914e3e16aabbfeb933112 from original public base and
T07 exact patch; all five remote changed blob IDs independently verified.
Local reconstructed commit identity is not the GitHub commit ID. No remote
writes by worker. Simulation of a passive educational 1D scalar dielectric
only: no PML, material fabrication, antenna/weapon, clinical, or hardware
validation claim.

## Numerical method
New native open FDTD entry point uses N electric endpoints and N-1 magnetic
edges, half electric control volume at each boundary, and finite real
nonnegative normalized boundary admittance Y. Outward normal flux is
Y times time-centered electric field; local solve remains explicit.
Y=0 reflects (magnetic wall), Y=sqrt(epsilon) matches continuum normal
incidence. Strict CFL c*dt/(dx*sqrt(min epsilon)) <1, roundoff margin.
Discrete positive energy and exact telescoping loss identity are derived
in updated native docs. The signed right-end discrete reflected amplitude
is r=(sqrt(eps)*cos(theta/2)-Y*cos(omega_dt/2))/
(sqrt(eps)*cos(theta/2)+Y*cos(omega_dt/2)) with exact discrete dispersion.
A local admittance is not frequency-independent PML behavior.
New method returns normalized initial/final and cumulative endpoint
removed energies. Passing returned fields preserves staggered restart.
Original periodic source prefix/entry point unchanged.

## Native numerical evidence
180 analytic discrete reflection cases using four spatial phases, three
materials, three Courant ratios and five normalized admittances, plus exact
restart, positive energy balance and 13 edge checks. Original periodic
27 mode/restart/energy and 20 input/boundary checks, native original
Helmholtz, power audit and oblique tests pass on direct O2/O1 scoped builds.
Original T07 benchmark 102 configs /294 native calls and 55,572 accepted
steps replayed using new TU, scientific CSV/VTK bit-identical to T07.
Pristine parent compile red for new open API.

Independent pulse oracle: 600nm spatial carrier, 24 wavelengths domain,
real normalized finite-band Gaussian packet (width1.2 wavelengths, center8
wavelengths), 12/24/48 points/wavelength, C=.35/.7/.95, n=1/1.5,
right admittance relative to n=0,.5,1,2, matching left admittance.
72 cases/run with 12 native restart chunks each, 86,568 steps and
74,710,824 node-time updates/run; independent exact discrete spectral
wave/reflected-image oracle over 48,456 field rows and 936 energy checkpoints.
Max E/H RMS8.83e-8/1.32e-7, reflected-energy fraction disagreement1.72e-13,
relative energy ledger1.05e-15 and independent modified energy1.77e-16.
Finite-band truncation/left-end small tails make pulse analytic comparison
approximate; exact standing wave boundary test is separate. Matched
worst reflected energy fraction at 12/24/48 ppw:
2.46097e-4 / 1.50022e-5 /9.31832e-7 (~264x reduction); not zero reflection.
Minimum observed fine matched residual1.15430e-8. Reflection and removal
only for these modeled packets and finite times.

48 independent dense heterogeneous cases, 37 steps/case (1776 steps),
408 returned E/H values, independently assembled block update and
accumulated boundary work: max state disagreement8.22e-15, relative ledger
2.32e-15. Total science configs 120/run, 88,344 steps/run, five actual
candidate passes (clean O2/O1 builds twice each plus independently applied
fresh patch) =600 configs and 441,720 native steps. All science CSV/VTK
bit-identical. Plots visually reviewed; VTK577 nodes/one polyline, 3462
coordinates and scalar values checked exactly; G's final padded zero is
explicitly not a physical edge. No 2D/3D electromagnetic model.

O2 pulse-only runtime in recorded runs .857/.778s for 74.71M node-time
updates (87.1/96.0M node-time updates/s), O1 1.121/1.173s
(66.6/63.7M). Includes 12 chunk calls and CSV history writes per case,
not initial spectral setup/output. Whole-process observations O2 run1
1.943s, O1 run1 2.280s, RSS8064 KiB both; compiler reports 496 bytes
bounded open function stack (O2). Native stores N electric, N-1 magnetic
and N coefficient doubles, O(N) memory and O(N*steps) work. Measurements
are host-dependent software cost benchmarks, not guaranteed performance.

## Reproduce
On exact published T07 checkout, after extracting package:
```sh
git -C /path/to/toxal apply "$PWD/candidate.patch"
bash run.sh /path/to/toxal build-O2 O2
bash run.sh /path/to/toxal build-O1 O1
python oracle.py build-O2/run1 analysis
python vtk_audit.py build-O2/run1
MPLCONFIGDIR=/tmp/g2t08-mpl python plots.py .
```
CMake/CTest targets are toxal_optical_fdtd_open_1d_tests and
toxal_optical_fdtd_1d_tests. Raw scientific data, compiler stack estimates,
native timing, focused test logs, exact source/patch/repro driver, and
all repeat hashes included.

Actual repository CMake Release core and both named optical FDTD test targets
built successfully with examples disabled and FMA IC0 disabled; scoped CTest
passed 2/2 (see cmake-test.log). Other CTest targets are not claimed.
Final qualification corrected a test-only unqualified abs call spotted by
CMake's float-conversion warning to explicit std::abs. The stricter
floating-point assertions passed independently at O2/O1 and fresh replay,
and CMake/CTest 2/2 passed again. Earlier CMake build warning remains in
historical log; cmake-strict-build.log is final test compilation. Solver and
all raw driver data unchanged; no claim based on earlier integer rounding.
