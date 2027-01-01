#pragma once
#include "toxal/physics/optics.hpp"
namespace toxal::optics {
enum class ExitWaveKind { Propagating, Critical, Evanescent };
struct ObliqueLogStackResult {
    Complex reflection;
    double reflectance;
    double log_transmittance; // natural log; -inf for zero normal exit flux
    double transmittance; // may underflow despite finite logarithm
    double log_tangential_amplitude; // natural log |t_E|, -inf for exact critical TM
    double transmission_phase_rad; // principal phase; zero sentinel if undefined
    bool phase_defined;
    ExitWaveKind exit_kind;
};
// Oblique incidence specified by conserved normalized tangential wavevector
// s=k_parallel/k0, 0<=s<incident_index (equivalent to n_i*sin(theta)).
// Direct s avoids angle rounding ambiguity at exactly critical s=n_exit.
// Passive nonmagnetic isotropic layers; real positive exterior indices.
// Reject real longitudinal phase magnitude >1e8 rad per layer.
[[nodiscard]] ObliqueLogStackResult oblique_incidence_log_stack(
    double wavelength_m,double incident_index,double exit_index,double tangential_index,
    Polarization polarization,std::span<const Layer> layers);
}
