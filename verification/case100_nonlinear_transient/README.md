# TOXAL Case 100: transient nonlinear storage and conductivity under a finite pulse
## Physical assumptions and native entry point
A homogeneous illustrative solid of length L=20 mm and cross section 2x2 mm
starts at 300 K. Both longitudinal ends are maintained at 300 K; other faces
insulated. Pulse Q(x,t)=3e6 sin(pi*x/L) sin²(pi*t/20) W/m³ for 0<=t<=20 s,
zero thereafter; study through 40 s. Solve for rise u=T−300 in kelvin.
Constitutive laws H(u)=C0[u+b*u²/2], C=dH/du=C0(1+b*u), conductivity
k(u)=k0(1+a*u). C0=2e6 J/(m³ K), k0=3 W/(m K). The three illustrative
variants (a,b) in 1/K: (0,0),(0,0.06),(0.08,0.06). These are assumptions,
not measured material properties. Passive volumetric heating, no electrical,
fluid, radiation, biological, device qualification or fabrication claim.

Native solve_nonlinear_heat_step_3d is used for every BE step. Its
constitutive callbacks receive the shifted scalar u, supply exact
cancellation-free quadratic enthalpy secants, isotropic SPD k(u), positive
degree-two conductivity averaging and Gauss8 independent storage audit.
P1 structured tetra mesh Nx x1x1, Nx=8,16,32; seven (Nx,dt) pairs per law:
(8,2),(16,1),(32,.5),(8,.5),(16,.5),(32,2),(32,1) seconds.
This includes coupled and separately controlled spatial/time sweeps.
CG Jacobi rel1e-10/abs1e-12, Picard tolerance 1e-8 K, max40.
The solver returned every accepted step with its independent storage and
frozen-system diagnostics, no failed/rejected steps.

## Reproducible evidence
Exact public owner/review source commit 4fb27c9f09b0ed665d3190a391f41fe014cf5edc,
tree 6bb46251c75b9f27cdb414ecf8e1dcaae7b7e28f, public main observed
45ec66e57ebe080020898a92144975903c671059. The native solver was unchanged during the benchmark; this review branch publishes only the reproducible study.
Actual 21 configurations per complete pass, 1080 accepted native BE steps,
three passes (O2, O2 repeat, O1) =3240 native accepted steps. Every native
deterministic CSV/VTK file matches byte-for-byte. Each complete run records
92532 node observations and 336 connectivity records across mesh variants.
9 actual native VTK scalar files validated against raw geometry and fields;
54/54 original scoped transient and nonlinear tests pass on both builds.
Timing CSVs purposely excluded from bitwise claim. Observed total compute
wall time inside all config loops: O2 ~9.95 s/repeat18.16 s; O1 ~13.23 s.
These are noisy concurrent cloud wall times including solve/audit/observer
serialization, not controlled speedup evidence. Per-config timings included.

## Independent references and checks
The 1D continuum problem is separable in cross section due to uniform
conditions. Independently implement finite volumes on scaled enthalpy
z=H/C0. Each internal face uses the Kirchhoff potential
w(u)=u+a*u²/2; at end faces, zero boundary potential with half-cell path.
Invert z stably; integrate with sparse BDF (n=128/256/512 cells). The exact
constant-case sine mode amplitude solves A'+lambda*A=(Q0/C0)*pulse(t)
with lambda=(k0/C0)(pi/L)^2 and matches refined FVM maximum sample
error ~1.10e-5 K. Separately solve BE at identical native dt with
Newton's method, n512, analytic Jacobian and same linear discrete
reference check (~1.07e-5 K), isolating spatial discretization from
time stepping. Reconstruct every tetra's exact quadratic enthalpy
integral from raw fields; compare native audit and ledger at each step.
Max storage discrepancy 4.72e-16 J, ledger discrepancy 4.83e-16 J;
maximum native physical closure residual 2.37e-11 J.
Source quadrature relative discrepancy 1.09e-8 versus exact spatial
sine integral. No physical energy-conservation or device guarantee.

## Results on these assumptions
Finest sampled native peaks: constant 311.308704 K, capacity
309.392216 K, combined 308.793186 K. Combined rise drops 22.24%
relative to constant case; not a measured material claim.
Independent FVM512/BDF peaks 311.383776/309.433185/308.838551 K.
Native separated mesh sweep dt=.5 Nx8→32 same-step FVM RMS improvements
11.40×/11.88×/15.14×; finest spatial RMS 0.003863/0.003599/0.002305 K.
Time sweep Nx32 dt2→.5 against continuous FVM BDF RMS improvements
3.91×/3.93×/3.90×; finest total RMS .09435/.07620/.07418 K.
Fine maximum cross-section variation in native fields .01435/.01262/.00361 K;
the 3D FEM approximates, not exactly preserves, the 1D continuum symmetry.
No claim of formal convergence order or continuum error bound.

## Replay
    git clone --single-branch --branch feature/box-study-verify-20261214 --depth 1 https://github.com/3more102/toxal.git source
    bash build.sh source clean-O2 O2
    ./clean-O2/case100 fresh
    (cd fresh && sha256sum -c ../native_raw_sha256.txt)
    bash build.sh source clean-O1 O1
    ./clean-O1/case100 fresh-O1
    (cd fresh-O1 && sha256sum -c ../native_raw_sha256.txt)
    OPENBLAS_NUM_THREADS=1 python oracle.py fresh reference-replay
    python verify_vtk.py fresh
    MPLCONFIGDIR=/tmp/toxal100-mpl python plots.py fresh reference-replay figures

GNU C++20, Python with NumPy/SciPy/Matplotlib. The review branch includes replay scripts, native step CSV and reference metrics, and SHA-256 checks for all deterministic raw files. The scripts regenerate the complete raw CSV and VTK dataset. No physical measurement. No new solver method
or source changes are claimed: this is a new, validated use of the actual
existing nonlinear transient FEM capability.
