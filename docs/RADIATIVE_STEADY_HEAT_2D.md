# Passive steady radiative/convection finite-volume surface boundary

The opt-in native 2D steady entry point uses the existing orthogonal
cell-centered two-point conduction grid, cellwise positive scalar
conductivities, and signed volumetric heat sources. A nonlinear side
must replace an explicitly insulated base face (empty callback).
Its separate prescribed air and radiative enclosure temperatures are
in kelvin; film coefficient is nonnegative and emissivity is in [0,1].
At least one of film or emissivity must be positive. Only ideal diffuse
gray exchange to a declared isothermal enclosure is modeled. There are
no view factors, radiosity, spectral emissivity, air flow or device claims.

At each face, with geometric area A and half-cell conductance G=kA/d,
solve the scalar balance for the actual surface temperature Ts:

  G(Tc-Ts) = A h (Ts-Ta) + A eps sigma (Ts^4-Tr^4).

sigma = 5.670374419e-8 W/(m² K⁴), constant. The equation is strictly
monotone in Ts for positive temperatures and its root lies between
min(Tc,Ta,Tr) and max(Tc,Ta,Tr). Stable difference-of-fourth-powers,
bracketed Newton and bisection resolve the face, then the actual
reported binary64 surface is rechecked against the independently
reported conductive/environmental heat balance. If the face cannot
be represented accurately enough under the declared tolerances,
the entire solve fails closed. Using the cell center directly as a
radiative surface can introduce an appreciable boundary modeling error.

The implicit slope is analytic:
  dq/dTc = G H'/(G+H'), H'=A(h+4 eps sigma Ts³).
It is positive and bounded by G. The resulting global Jacobian is
a symmetric positive anchored conduction matrix. Native CG Newton
increments are backtracked until the independently recomputed
physical residual norm decreases, while all iterates remain inside
the explicitly declared finite positive temperature window. Initial
temperature, ambient/reference temperatures and output surfaces all
obey that window. This is a numerical domain control, not a validated
material operating-temperature range. The cell residual acceptance
uses max(absolute cell tolerance, relative tolerance times maximum
absolute face/source heat); local surface balance uses its own
independent absolute/relative tolerance. A converged result includes
all signed Cartesian face heats, separate convective/radiative and
conductive terms, analytic tangent and energy balance. Failed Newton,
linear, line search, face resolution and numeric range statuses do
not expose a qualified field or face ledger.

The no-radiation limit agrees with the existing linear convection
solver; the nonlinear-only anchor case and opposing air/radiation
heat exchange are valid. Assumptions exclude radiation between
unknown surfaces, anisotropic/off-diagonal materials, nonorthogonal
grids, temperature-dependent material behavior, transient/nonlinear
storage, and physical/device certification. Use only constant supplied
coefficients within the declared model. See independent sparse and
60-digit analytic slab references in the verification folder.
