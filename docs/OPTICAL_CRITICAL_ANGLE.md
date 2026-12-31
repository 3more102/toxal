# Oblique dielectric stack: the critical-angle limit

`oblique_incidence_stack` now supports finite isotropic passive layers
with zero longitudinal wavevector, including an exactly critical
lossless exit medium. The incident angle remains in [0, pi/2);
polarizations use tangential electric-field amplitudes.

For transverse normalized wavevector s, q = sqrt(n²-s²), admittances
are q (TE) and n²/q (TM). Near q=0 the ordinary scattering-interface
formula loses accuracy or becomes singular, even though the finite
layer's tangential E/H state is well-defined. The alternative backward
state cascade uses cos(kdq), sin(kdq)/q and q sin(kdq); the first
sine ratio tends to kd. Each layer's transfer matrix is scaled by
exp(i kdq) to avoid exponentially growing propagation factors in passive
media, and its state is normalized while accumulating logarithmic
attenuation and phase. No small positive loss is inserted or required.
At a critical TM exit the outgoing E/H seed is (0,1) up to scale;
at a critical TE exit it is (1,0); the transmitted normal power is zero
for both. Tangential TM transmission amplitude is zero there. Near
grazing, the known incident longitudinal phase in an identical real
medium is preserved even if sin(angle) rounds to unity. The ordinary
cascade is retained outside the near-critical/grazing case; zero-width
skip and existing passive index validation remain in effect.

The implementation still evaluates finite binary64 inputs and does
not guarantee accurate arithmetic at arbitrary extreme index/thickness
ranges, anisotropic, nonlinear, active, dispersive, magnetic or
measured materials. No fabrication, device, electrical or physical
qualification claim is made. Use independent reference calculations
and mesh convergence for engineering interpretation.
