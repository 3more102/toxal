#pragma once
#include <array>
#include <span>
#include <vector>
namespace toxal::physics {
// Passive real symmetric conductivity/permittivity tensor, SI-consistent
// units chosen by caller, order xx yy zz xy xz yz.
using StaticLaminateTensor=std::array<double,6>;
using StaticLaminateVector=std::array<double,3>;
struct StaticLaminatePhase {
    StaticLaminateTensor tensor;
    double thickness_weight; // nonnegative; normalized internally
};
struct StaticLaminateConcentration {
    StaticLaminateVector gradient,flux; // flux=K*gradient (not negative heat flux)
    double energy_density; // gradient dot flux (no factor 1/2)
};
struct StaticLaminateResult {
    StaticLaminateTensor effective_tensor;
    StaticLaminateVector effective_flux,averaged_phase_gradient,averaged_phase_flux;
    std::vector<StaticLaminateConcentration> phases; // all input phases
    double effective_energy,averaged_phase_energy;
    double gradient_relative_residual,flux_relative_residual,energy_relative_residual;
};
// Exact continuum cell solution for flat infinite periodic layers with
// full real SPD tensors, coordinate-aligned layer normal (0/1/2), prescribed
// cell-average gradient. Uses SPD Schur complements, common normal flux,
// and common tangential gradients, not isotropic arithmetic averaging.
// Finite precision, not an interval certificate. Throws if tensor SPD,
// output range, or independently reconstructed conservation is unresolved.
[[nodiscard]] StaticLaminateResult homogenize_anisotropic_static_laminate(
    std::span<const StaticLaminatePhase> phases,unsigned normal_axis,
    StaticLaminateVector mean_gradient);
}
