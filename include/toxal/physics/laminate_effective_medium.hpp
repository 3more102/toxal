#pragma once
#include "toxal/physics/optics.hpp"
#include <array>
#include <span>

namespace toxal::optics {

// Quasistatic homogenization of planar, subwavelength, isotropic,
// nonmagnetic dielectric lamellae. Relative epsilon is passive with positive
// real part; thickness fractions are nonnegative and sum to one.
struct LaminateConstituent {
    Complex relative_permittivity;
    double thickness_fraction;
};
struct LaminateEffectiveMedium {
    Complex epsilon_parallel; // in-plane arithmetic average
    Complex epsilon_normal;   // layer-normal harmonic average
};
[[nodiscard]] LaminateEffectiveMedium laminate_effective_permittivity(
    std::span<const LaminateConstituent> constituents);

// Symmetric complex relative permittivity, order xx, yy, zz, xy, xz, yz.
// Finite nonzero layer-normal; directly weighted transverse components and
// exponent-safe products preserve high-contrast terms near principal axes.
[[nodiscard]] std::array<Complex,6> laminate_permittivity_tensor(
    const LaminateEffectiveMedium& medium, std::array<double,3> layer_normal);

// Exact homogeneous uniaxial slab response for the effective medium,
// with optic axis perpendicular to its planar interfaces. Real positive
// isotropic exterior media, tangential electric amplitudes. This is the
// ideal homogenized model, not an exact finite-period multilayer model.
// Rotated tensor propagation, spatial dispersion and active materials
// are not supported.
[[nodiscard]] StackResult uniaxial_laminate_slab(
    double wavelength_m, double incident_index, double exit_index,
    double angle_rad, Polarization polarization,
    const LaminateEffectiveMedium& medium, double thickness_m);

} // namespace toxal::optics
