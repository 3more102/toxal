#pragma once
#include "toxal/physics/optical_lorentz_fdtd_1d.hpp"
#include <array>
#include <complex>
#include <span>
#include <vector>
namespace toxal::optics {
struct LorentzDielectricEvaluation {
    std::complex<double> permittivity;
    // Derivatives in log parameter coordinates: epsilon_inf, strength,
    // omega0, damping. Zero strength or damping has a zero log derivative.
    std::array<std::complex<double>,4> log_derivative;
};
// exp(-i omega t) passive single-pole constitutive law, frequencies rad/s.
// omega=0 is the static limit; undamped exact resonance is singular unless
// strength=0. Uses scaled long-double frequency ratios to avoid raw squares.
[[nodiscard]] LorentzDielectricEvaluation evaluate_lorentz_dielectric(
    double omega_rad_s,const LorentzDielectric1D&);
struct LorentzPermittivitySample {
    double omega_rad_s;
    std::complex<double> relative_permittivity;
    double weight{1.};
};
struct LorentzFitOptions {
    std::size_t maximum_iterations{128},maximum_trials_per_iteration{24};
    double projected_gradient_tolerance{1e-10};
    double initial_damping{1e-3};
    double relative_rank_tolerance{1e-8};
};
enum class LorentzFitStatus { ProjectedStationary, IterationLimit, LineSearchFailed };
struct LorentzFitIteration {
    std::size_t iteration;
    LorentzDielectric1D material;
    double objective,projected_gradient_inf,damping;
    bool accepted;
};
struct LorentzFitResult {
    LorentzDielectric1D material;
    LorentzFitStatus status{LorentzFitStatus::IterationLimit};
    double initial_objective{},objective{},projected_gradient_inf{};
    // Eigenvalues of weighted normal matrix J^T J in log coordinates.
    // Rank is a local numerical diagnostic, not global identifiability.
    std::array<double,4> normal_eigenvalues{};
    std::size_t numerical_rank{},evaluation_count{},accepted_iterations{};
    std::vector<LorentzFitIteration> trace;
};
// Fits one passive pole to finite samples with Im(epsilon)>=0. All four
// fit bounds and initial parameters must be strictly positive and ordered.
// Weighted half mean-square complex residual, bounded log coordinates,
// projected damped Gauss-Newton with accepted objective strictly decreasing.
// No claim of global optimum, uncertainty calibration or experimental fit.
[[nodiscard]] LorentzFitResult fit_lorentz_dielectric(
    std::span<const LorentzPermittivitySample> samples,
    const LorentzDielectric1D& initial,const LorentzDielectric1D& lower,
    const LorentzDielectric1D& upper,const LorentzFitOptions& = {});
}
