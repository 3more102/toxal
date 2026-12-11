#pragma once
#include "toxal/physics/optics.hpp"
#include <complex>
#include <cstddef>
#include <span>
#include <vector>

namespace toxal::optics {
// Electric field normalized to unit incident tangential E. SI coordinates,
// exp(-i omega t), nonmagnetic isotropic media, normal incidence.
struct Helmholtz1DResult {
    std::vector<std::complex<double>> electric_field;
    std::vector<double> cell_absorptance;
    std::complex<double> reflection;
    std::complex<double> transmission;
    double reflectance;
    double transmittance;
    double absorptance;
    double power_balance_residual;
};
// P1 FEM on an ordered mesh; one passive relative permittivity per cell.
// Exact outgoing impedance conditions in lossless exterior half spaces.
// Reference planes are the first and last mesh nodes.
[[nodiscard]] Helmholtz1DResult solve_helmholtz_1d(
    double wavelength_m, double incident_index, double exit_index,
    std::span<const double> nodes_m,
    std::span<const std::complex<double>> relative_permittivity);

// Homogeneous, nonmagnetic scalar normal-incidence benchmark, exp(-i omega t).
// Unit incident electric field enters at nodes_m.front(). A graded complex
// stretch begins at nodes_m[pml_begin_node] and the last node has E = 0.
struct MatchedLayer1DResult {
    std::vector<std::complex<double>> electric_field;
    std::complex<double> reflection;
    double reflectance;
};
[[nodiscard]] MatchedLayer1DResult solve_matched_layer_1d(
    double wavelength_m, double refractive_index, std::span<const double> nodes_m,
    std::size_t pml_begin_node, double max_stretch_imag, unsigned grading_power = 3);

// TE (E_y), oblique incidence with unit incoming field. One passive
// permittivity per cell before the matched layer. The layer is a homogeneous
// continuation of the real exit medium; its normal wave must be propagating.
[[nodiscard]] MatchedLayer1DResult solve_te_oblique_matched_layer_1d(
    double wavelength_m, double incident_index, double exit_index, double angle_rad,
    std::span<const double> nodes_m,
    std::span<const std::complex<double>> physical_relative_permittivity,
    std::size_t pml_begin_node, double max_stretch_imag, unsigned grading_power = 3);

// TM (Z0*H_y), normalized to a unit incident magnetic scalar. The
// reported reflection is for tangential E, not H. The conducting end wall
// imposes zero weighted normal derivative, rather than zero magnetic field.
struct TmMatchedLayer1DResult {
    std::vector<std::complex<double>> scaled_magnetic_field;
    std::complex<double> reflection;
    double reflectance;
};
[[nodiscard]] TmMatchedLayer1DResult solve_tm_oblique_matched_layer_1d(
    double wavelength_m, double incident_index, double exit_index, double angle_rad,
    std::span<const double> nodes_m,
    std::span<const std::complex<double>> physical_relative_permittivity,
    std::size_t pml_begin_node, double max_stretch_imag, unsigned grading_power = 3);

// Scalar field normalized to unit incident scalar amplitude: E_y for TE,
// Z0*H_y for TM (the TM scalar is normalized independently of E_x).
// Reflection/transmission use tangential E amplitudes, matching optics.hpp.
struct ObliqueHelmholtz1DResult {
    std::vector<std::complex<double>> scalar_field;
    std::vector<double> cell_absorptance;
    std::complex<double> reflection;
    std::complex<double> transmission;
    double reflectance;
    double transmittance;
    double absorptance;
    double power_balance_residual;
};
// Isotropic nonmagnetic passive layers; real positive exterior indices.
// Angle from normal in radians. Evanescent and exact critical-angle exits
// are supported (zero normal transmitted power); zero TM permittivity excluded.
[[nodiscard]] ObliqueHelmholtz1DResult solve_oblique_helmholtz_1d(
    double wavelength_m, double incident_index, double exit_index,
    double angle_rad, Polarization polarization, std::span<const double> nodes_m,
    std::span<const std::complex<double>> relative_permittivity);
} // namespace toxal::optics
