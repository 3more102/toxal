# Planar TM surface-plasmon numerical stability

The existing planar_surface_plasmon API describes an ideal flat interface
between a lossless dielectric epsilon_d>0 and passive metal epsilon_m
with Re(epsilon_m)<-epsilon_d and Im(epsilon_m)>=0. This supported branch
and existing invalid-input rules are unchanged.

Using normalized wave numbers b=beta/k0, the dispersion is
b²=epsilon_d epsilon_m/(epsilon_d+epsilon_m). The original code evaluated
the decays using sqrt(b²-epsilon_d) and sqrt(b²-epsilon_m).
Near the dielectric light line the first subtraction loses its small
positive result; even accepted results can have enormous relative error.
A raw product can also overflow despite finite physical-model propagation.

Use the shared decay factor q=1/sqrt(-(epsilon_d+epsilon_m)):
normalized kappa_d=epsilon_d*q and kappa_m=-epsilon_m*q.
This enforces the unsquared TM boundary relation
kappa_d/epsilon_d+kappa_m/epsilon_m=0. For beta, form
sqrt(epsilon_d)*sqrt(1-epsilon_d/(epsilon_d+epsilon_m)).
Use wider intermediates before checking that API outputs fit double.

The metal imaginary decay itself can cancel near Re(epsilon_m)=-2epsilon_d
at tiny loss. Let a=-Re(epsilon_d+epsilon_m)>0, eta=Im(epsilon_m)>=0,
M=hypot(a,eta), u=sqrt((M+a)/2), v=eta/(2u). Then
Im(kappa_m)= (v/M)*[(epsilon_d-a)-eta²/(M+a)].
This is equivalent to the shared-factor expression but retains the cubic
small-loss imaginary contribution instead of rounding it away.

Intensity attenuation length is 1/(2 Im(beta)) from the wider beta;
infinity means lossless or longer than representable double range.
A rounded real beta may coincide with the dielectric light line even
though its separately computed decay remains accurately nonzero.

This is a numerical algorithm correction, not a claim of physical realization
at extreme mathematical stress contrasts. Illustrative Drude curves are
not fitted material parameters; normalized analytic H_y profiles are
derived from the computed decay constants, not FEM or measured fields.
No fabricated structures, device certification, 3D claim or high-power
operation is implied.
