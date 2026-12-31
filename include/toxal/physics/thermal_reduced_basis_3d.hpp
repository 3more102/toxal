#pragma once
#include "toxal/fem/diffusion_3d.hpp"
#include <vector>

namespace toxal::physics {
struct ThermalAffineParameters3D {
    std::vector<double> conductivity_weights;
    std::vector<double> source_weights;
};
struct ThermalAffineCoupon3D {
    fem::TetrahedralMesh3D mesh;
    // Vertices clamped to zero temperature rise; unassigned exterior faces
    // insulated. Each connected component requires an anchor.
    std::vector<std::size_t> fixed_nodes;
    double reference_temperature_K{300.};
    // Affine nonnegative scalar cellwise conductivity/source components.
    std::vector<std::vector<double>> conductivity_modes_W_m_K;
    std::vector<std::vector<double>> source_modes_W_m3;
    ThermalAffineParameters3D min_parameters,max_parameters;
};
struct ThermalReducedTrainingOptions3D {
    std::size_t maximum_rank{16};
    double snapshot_relative_drop{1e-10};
    linalg::SolverOptions full_solver{};
};
struct ThermalReducedPredictionOptions3D {
    double relative_residual_tolerance{1e-3};
    double absolute_residual_tolerance_W{1e-12};
};
enum class ThermalReducedStatus3D { Accepted, OutOfDomain, ResidualTooLarge };
struct ThermalReducedPrediction3D {
    ThermalReducedStatus3D status{ThermalReducedStatus3D::OutOfDomain};
    // No field for out-of-domain. ResidualTooLarge field is diagnostic only,
    // not qualified. To obtain full FEM, use make_affine_thermal_rise_problem_3d.
    std::vector<double> trial_temperature_rise_K;
    double residual_norm_W{},rhs_norm_W{},residual_limit_W{};
    double generated_heat_W{},constraint_outward_heat_W{},signed_balance_defect_W{};
    double galerkin_energy_defect_W_K{};
};
class ThermalReducedBasis3D {
public:
    [[nodiscard]] std::size_t rank() const noexcept{return basis_.size();}
    [[nodiscard]] std::size_t training_samples() const noexcept{return training_samples_;}
    [[nodiscard]] std::size_t stored_double_count() const noexcept;
    [[nodiscard]] double reference_temperature_K() const noexcept{return reference_;}
    [[nodiscard]] ThermalReducedPrediction3D predict(
        const ThermalAffineParameters3D& parameters,
        const ThermalReducedPredictionOptions3D& options={})const;
private:
    friend ThermalReducedBasis3D train_thermal_reduced_basis_3d(
        const ThermalAffineCoupon3D&,const std::vector<ThermalAffineParameters3D>&,
        const ThermalReducedTrainingOptions3D&);
    ThermalAffineParameters3D min_,max_;
    double reference_{};
    std::size_t training_samples_{};
    std::vector<bool> fixed_;
    std::vector<std::vector<double>> basis_,load_,reduced_load_;
    // Full affine component matrices are retained for residuals of the
    // actual rounded returned field, including constrained reactions.
    std::vector<linalg::CsrMatrix> stiffness_;
    std::vector<std::vector<double>> reduced_stiffness_;
};

// Construct the conventional native FEM problem for temperature rise.
// Uses exactly the same affine cell coefficients as the reduced trainer.
[[nodiscard]] fem::ScalarDiffusion3DProblem make_affine_thermal_rise_problem_3d(
    const ThermalAffineCoupon3D& coupon,const ThermalAffineParameters3D& parameters);

// Classical snapshot reduced-basis Galerkin, not neural: conventional native
// P1 full FEM snapshots, Euclidean two-pass orthonormalization, affine
// stiffness/action and load projection, online SPD solve and explicit
// full-order weak residual audit. No certified continuum or state error bound.
[[nodiscard]] ThermalReducedBasis3D train_thermal_reduced_basis_3d(
    const ThermalAffineCoupon3D& coupon,
    const std::vector<ThermalAffineParameters3D>& training,
    const ThermalReducedTrainingOptions3D& options={});
} // namespace toxal::physics
