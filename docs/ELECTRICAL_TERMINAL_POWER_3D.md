# DC terminal power audit

`toxal::physics::audit_dc_terminal_power_3d` compares the solved
volume integral of Joule heating against power delivered at voltage
terminals using a separate surface-flux integration. The caller
passes the electrical problem with the conductivity values actually
used for the solved field, a positive integer tag per Dirichlet
triangle, and the converged DC Joule result. For a coupled solve the
conductivity must correspond to the accepted last electrical iterate,
not the nominal reference material.

For terminal i, outward current is the signed integral of J·n on
its triangles; input power is −Vi times that current. All faces with
one tag must share one nodal voltage. The report contains each current
and power, total terminal power, net outward current, and terminal
minus total Joule power. The auditor rejects missing terminal tags,
terminal values inconsistent with the solution, and electrical sources
or non-voltage boundary conditions. It is not a floating-electrode
solution or a certificate of local flux conservation. P1 face fluxes
are not weak reactions; their mismatch is reported, not forced to
zero. Keep the net current residual in view when using nonzero
common-mode voltages.

## Verified cases

The unit cube with σ=3 S/m and a 2 V drop produces −6/+6 A outward
at the high/low terminals and 12 W input. A two-way feedback case
uses σ(T)=3[1+0.2(T−300)], thermal conductivity 2 W/(m·K), and
T=300 K at y=0 and y=1. In the continuum the electric field is uniform
along x, so the temperature follows
T(y)=300+[cos(β(y−1/2))/cos(β/2)−1]/0.2 with β=√1.2.
Integrating the analytical conductivity gives 13.363905654 W.

With a 2×12×2 box discretization (288 tetrahedra), 22 coupling
iterations gave 13.353057984 W at the terminals and 13.353030130 W
from Joule heating, a difference of about 0.0000279 W. The terminal
power error relative to the continuum is about 0.0812%; maximum nodal
temperature error is 0.002282 K. Re-evaluating the terminal fluxes with
the nominal conductivity destroys the feedback and yields about 12 W.
These are independent checks of this specific fixture, not guarantees
for arbitrary electrodes, nonlinear laws, or meshes.
