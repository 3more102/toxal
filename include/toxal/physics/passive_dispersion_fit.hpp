#pragma once
#include "toxal/physics/lorentz_dielectric_fit.hpp"
#include <complex>
#include <vector>
namespace toxal::optics {
struct PassiveLorentzPole {double strength{},resonance_rad_s{},damping_rad_s{};};
struct PassiveDebyePole {double strength{},relaxation_rate_rad_s{};};
struct PassiveDispersionModel {
    double epsilon_infinity{};
    std::vector<PassiveLorentzPole> lorentz;
    std::vector<PassiveDebyePole> debye;
};
struct PassiveDispersionEvaluation {
    std::complex<double> permittivity;
    // Log coordinates: epsilon_inf, per Lorentz strength/omega0/damping,
    // then per Debye strength/relaxation_rate. Strict positive parameters.
    std::vector<std::complex<double>> log_derivative;
};
[[nodiscard]] PassiveDispersionEvaluation evaluate_passive_dispersion(double omega_rad_s,const PassiveDispersionModel&);
enum class PassiveDispersionOptimizerStatus { ProjectedStationary,IterationLimit,LineSearchFailed };
enum class PassiveDispersionFitStatus { LocallyQualified,RankDeficient,TrainingMismatch,HeldoutMismatch,OptimizationIncomplete,RankAuditUnavailable };
struct PassiveDispersionFitOptions {
    std::size_t maximum_iterations{200},maximum_trials_per_iteration{24};
    double projected_gradient_tolerance{1e-10},initial_damping{1e-3};
    double relative_singular_rank_tolerance{1e-6};
    double maximum_training_rms{1e-3},maximum_heldout_rms{1e-3};
};
struct PassiveDispersionFitStep {
    std::size_t iteration{};double objective{},projected_gradient_inf{},damping{};bool accepted{};
    PassiveDispersionModel trial_model; // actual evaluated candidate
};
struct PassiveDispersionFitResult {
    PassiveDispersionModel model;
    PassiveDispersionOptimizerStatus optimizer_status{PassiveDispersionOptimizerStatus::IterationLimit};
    PassiveDispersionFitStatus status{PassiveDispersionFitStatus::OptimizationIncomplete};
    double initial_objective{},objective{},projected_gradient_inf{},training_rms{},heldout_rms{};
    std::vector<double> singular_values; // weighted real Jacobian, descending
    std::size_t numerical_rank{},parameter_count{},active_bounds{},evaluation_count{},accepted_iterations{}; // objective/heldout evaluations; rank audit separate
    bool rank_audit_converged{};
    std::vector<PassiveDispersionFitStep> trace;
};
// Positive log coordinates, each family strictly ordered via declared
// disjoint pole-frequency boxes. At most 4 total poles/3 per family.
// Disjoint training/held-out frequency sets. Local fit and rank/held-out
// qualification are diagnostic only; no global identifiability, physical
// material or uncertainty claim.
[[nodiscard]] PassiveDispersionFitResult fit_passive_dispersion(
    std::span<const LorentzPermittivitySample> training,std::span<const LorentzPermittivitySample> heldout,
    const PassiveDispersionModel& initial,const PassiveDispersionModel& lower,const PassiveDispersionModel& upper,
    const PassiveDispersionFitOptions& options={});
}
