# Rotated transverse dielectric birefringence and log Jones response

This finite normal-incidence optical model represents nonmagnetic
dielectric layers with positive-real passive complex transverse
eigenpermittivities and an in-plane axis angle. Unlike the fixed
circular eigenchannel model, different layer rotations mix the
laboratory Jones components. This is a coupled four-component
(E_x,E_y,H_x,H_y) transfer model, where H is the corresponding
scalar-admittance-oriented magnetic state in the transverse plane.
It is not an arbitrary tilted-axis or general vector Maxwell solver.

For each layer rotate E and H into its two local eigenaxes, apply
the ordinary scalar dielectric E/H transfer to each eigenmode,
and rotate back. The complex backward transfer uses the passive
scaled log-stack formulas. Two outgoing basis columns are
propagated simultaneously, but each column and each nonzero local
eigencomponent has its own positive normalization before the
common column scale is restored. This preserves aligned opaque
eigenchannels even when their attenuations differ greatly.
No exponentially growing transfer entries are directly constructed.

At the entrance the normalized column matrices E,H satisfy
D=E+H/n_i. Solve D z=2 a for normalized incident laboratory Jones
vector a. Reflection is (E-H/n_i)z/2. The physical transmitted
Jones components recover their distinct cumulative logarithmic
column scales, with exterior power normalization sqrt(n_e/n_i).
The output polarization is normalized before exponentiation, so
logarithmic transmitted power and normalized laboratory Stokes
can remain defined when linear power underflows.

Important limitation: strongly unequal attenuation can drive the
two propagated columns nearly parallel when rotated. Then the
entrance 2x2 inverse is unreliable despite each column being finite.
An infinity-norm condition diagnostic and a phase/roundoff
heuristic explicitly screen this failure; no output is reported
when the entrance inverse is unresolved. These diagnostics are
not rigorous error bounds. A positive energy sanity check is used;
the residual 1-R-T is exposed only as unaccounted-power diagnostic,
not an independent absorption integral. Zero computed output
fields carry explicit undefined polarization. Exact real-axis
orientation and finite phase-resolution domain are specified by
the represented input; no material/physical validation is implied.

Independent 120-digit unscaled 4x4 characteristic matrices and
full Jones reconstruction compare accepted results. Reference
rank loss in extreme cases is also tracked without fabricating
a finite answer. Requires mpmath.

```bash
verification/experiments/optical_rotated_birefringent_log/run.sh . /tmp/toxal-rotated-stack
```

Observed 96-case replay against the independent 120-digit unscaled
coupled-matrix reference. Seventy-two resolved, 24 explicitly withheld
for an unresolved entrance inverse; in 16 of the withheld cases the
reference itself lost matrix rank at 120 digits. Eight polarized
linear-power underflows retained finite logarithms and defined
normalized Stokes; four exactly zero fields were explicitly undefined.
Maximum observed absolute log-power error 4.097e-13, normalized
Stokes component error 5.541e-17, and unaccounted-power discrepancy
1.111e-16. Largest resolved reference entrance condition about
47.079. These are finite benchmark observations, not a universal
conditioning certificate, material characterization or measurement.
