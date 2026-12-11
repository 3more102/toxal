# Coherent planar optical two-port reference

`toxal/physics/coherent_two_port.hpp` extends the isotropic oblique stack reference
to simultaneous coherent illumination from two propagating, lossless exterior
ports. Both excitations share the same transverse wavevector and TE or TM
polarization. The right angle follows Snell's law; the reversed layer sequence
provides right-incidence amplitudes. Port planes lie at the outer stack faces.

Tangential electric amplitudes are normalized by the square root of real exterior
admittance (TE: n cos(theta), TM: n/cos(theta)). The outgoing power waves obey
b = S a. Reciprocity requires S12 = S21. Passivity requires I - S* S to be
positive semidefinite, where S* is the conjugate transpose. Its two eigenvalues
bound the absorbed fraction for any unit-power coherent excitation. The
implementation audits both conditions and rejects unresolved numerical states.
Only roundoff-scale eigenvalue excursions are clipped.

`coherent_power` returns incident, outgoing and signed residual absorbed power.
The residual is not an independent volume integral. A maximum near one suggests
a coherent perfect absorption condition, not proof of a root or an optimized
device. No evanescent exterior ports, anisotropy, gain, finite beams or
incoherent phase averaging are supported. Near-grazing/critical or ill-conditioned
states may be rejected.

CTest target: `toxal_coherent_two_port_tests`. Tests include lossless unequal
exterior media, TE/TM reciprocity, asymmetric passive stacks, one-sided parity,
phase sweeps, independent even/odd Fabry-Perot eigenchannels and invalid ports.

At oblique incidence an independent single-film round-trip sum checks all four
complex scattering coefficients, including transmission phase and power-wave
normalization for unequal exterior media. Both TE and TM are tested with lossy
and lossless films, along with the predicted outgoing waves for simultaneous
complex illumination. This is not an independent volume-loss measurement.

## Run the phase-sweep example

With `TOXAL_BUILD_EXAMPLES=ON` (the default), build the example and run either
polarization:

```sh
cmake --build build --target toxal_coherent_two_port
./build/toxal_coherent_two_port te
./build/toxal_coherent_two_port tm
```

The executable prints all four complex S parameters for a lossy film at
35 degrees, then four CSV data rows for relative right-port phases 0, 90, 180
and 270 degrees. Incident total power is one; the outgoing wave amplitudes use
the same power-wave normalization. The last column is the signed difference
between incident and outgoing power, not a volume integral. Other film
parameters are fixed in this example. On multi-config builds, add
`--config Release` and use the configuration's executable subdirectory.

The energy-balance regression also compares the signed port residual against
dielectric dissipation independently integrated from the forward and backward
fields inside a single film. It uses oblique TE and TM, unequal lossless
exteriors, lossless and absorbing films, and multiple coherent drives. The TM
integral includes the longitudinal electric field. This is a test reference
for the specified film, not a general volume-loss API.
