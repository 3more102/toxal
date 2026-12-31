#pragma once
#include <complex>
#include <span>

namespace toxal::optics {
using Complex = std::complex<double>;
// SI units; exp(-i omega t), passive media have Im(epsilon), Im(n) >= 0.
struct Layer {
    Complex index;
    double thickness_m;
};
struct StackResult {
    Complex reflection;
    Complex transmission;
    double reflectance;
    double transmittance;
    double absorptance;
};
// Normal incidence, nonmagnetic isotropic layers, real positive exterior indices.
[[nodiscard]] StackResult normal_incidence_stack(double wavelength_m,
    double incident_index, double exit_index, std::span<const Layer> layers);
// Passive Drude relative permittivity; frequencies in rad/s.
[[nodiscard]] Complex drude_permittivity(double omega, double epsilon_infinity,
    double plasma_frequency, double collision_frequency);
[[nodiscard]] Complex passive_index(Complex relative_permittivity);

struct KerrResult {
    double index_shift;
    double phase_shift_rad;
};
// Prescribed uniform intensity, instantaneous scalar Kerr response; not a self-consistent solve.
[[nodiscard]] KerrResult kerr_phase(double wavelength_m, double n2_m2_per_w,
    double intensity_w_per_m2, double length_m);

struct SurfacePlasmon {
    Complex beta_per_m;
    Complex dielectric_decay_per_m;
    Complex metal_decay_per_m;
    double intensity_propagation_length_m;
};
// Bound TM mode at a planar interface between a lossless dielectric and passive metal.
// Stable shared decay factor near the dielectric light line; infinity in the
// propagation length means lossless or beyond representable double range.
[[nodiscard]] SurfacePlasmon planar_surface_plasmon(double wavelength_m,
    double dielectric_permittivity, Complex metal_permittivity);

// Tangential electric-field amplitudes for both polarizations.
// Angle is in radians, measured from the interface normal in the incident medium.
// Exit may be evanescent (zero transmitted normal power); exact critical
// angles in any retained medium are excluded.
enum class Polarization { te, tm };
[[nodiscard]] StackResult oblique_incidence_stack(double wavelength_m,
    double incident_index, double exit_index, double angle_rad,
    Polarization polarization, std::span<const Layer> layers);
} // namespace toxal::optics
