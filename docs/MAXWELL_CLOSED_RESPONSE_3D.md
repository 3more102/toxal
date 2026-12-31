# Prepared passive closed-cavity frequency-domain Nedelec response

The existing native first-order Nedelec tetrahedral driven-Maxwell API
already supports prescribed weak loads at a single frequency. This new
separate prepared solver owns a conforming mesh and real positive isotropic
cell materials and caches the existing full-exterior PEC cavity K/M
operators once. For each declared positive vacuum wavenumber k0 and
strictly positive uniform loss tangent tau, solve
    A x = b, A=K-(1+i*tau) k0² M
in the same global edge ordering (homogeneous PEC eliminates constrained
edges). Time convention exp(-i omega t). This is a closed mathematical
dielectric model, not an open/radiating model, antenna, directional source
device, port, PML, actual resonator Q or material dispersion law.
The wave forcing in the validation suite is only a smooth mathematical
manufactured source on a closed domain. No new spatial-source production
API is proposed (prior spatial quadrature work exists).

## Conditioning and diagnostics
For positive real material mass M and tau>0,
 -Im(x^H A x)=tau*k0²*x^H M x >0 for nonzero reduced x.
This supplies a mass-metric uniqueness/dissipation floor, not an estimate
of the Euclidean condition number. A zero loss tangent is deliberately
unsupported here (the earlier unprepared API remains available).
The new paired-complex row diagonal inverse is
D_ii^-1=1/(K_ii-k0²*M_ii-i*tau*k0²*M_ii), so cancellation of the real
diagonal alone does not invalidate it. Form paired real block for D^-1 A,
and scale weak loads with the same complex factor. Native GMRES is used
without additional preconditioner. The scaled residual tolerance is
tightened using the conservative relation
 ||r_original|| <= max_i |D_ii| * ||r_scaled||
with rounding margin; the original reduced pencil is independently
multiplied and screened before qualification. Its actual residual norm
and requested original absolute/relative tolerance define qualification,
together with the native scaled solver status. The returned embedded
field diagnostics are for the scaled system, while original-relative
residual and converged_original describe the unscaled physical pencil.
A finite iteration limit can still report nonconvergence. Invalid
material/loss/load/options and unsupported numerical ranges fail closed.

The native existing power audit separately compares source work,
operator dissipated power, direct cell-integrated loss and residual work
against the unscaled operator with explicit complex materials. These are
independent diagnostics, not a convergence guarantee. Minimum/maximum
complex diagonal magnitudes are reported as scale diagnostics only.
For the uniform loss tangent, the positive mass-loss coefficient is
tau*k0² (SI inverse-square metres).

## Verification
Independent analytical closed-box manufactured Ez field
sin(pi*x/L) sin(pi*y/L), constant along z; PEC tangential trace vanishes
on all faces. Its continuum curl-curl eigenvalue is 2*pi²/L², so
forcing of amplitude that eigenvalue yields complex response
lambda / [lambda-(1+i*tau)*k0²*eps_r].
The verification constructs the smooth weak source using existing
native tetrahedral quadrature, then solves across frequencies and mesh
resolutions. Independent SciPy assembly and complex sparse solves,
higher-order Duffy source integral, direct mass loss and continuum field
L2 checks distinguish algebraic accuracy from spatial error. Separately,
exact discrete eigenmode forcing, real-diagonal cancellation and budget
rejection controls exercise the new response API. No hardware, physical
measurement or open-cavity performance claim.
