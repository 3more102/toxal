#pragma once
#include "toxal/physics/electrothermal_3d.hpp"

namespace toxal::physics {
struct ElectrothermalReducedParameters3D {
    std::vector<double> electrical_conductivity_weights;
    std::vector<double> thermal_conductivity_weights;
    std::vector<double> base_heat_weights;
    double drive_voltage_V{};
};
struct ElectrothermalReducedCoupon3D {
    fem::TetrahedralMesh3D mesh;
    // Unit-drive lifting values in [0,1]. Actual voltage = drive*value.
    std::vector<fem::DirichletConstraint3D> normalized_electrical_constraints;
    // Zero temperature rise; all other boundaries insulated.
    std::vector<std::size_t> thermal_fixed_nodes;
    double reference_temperature_K{300.};
    std::vector<std::vector<double>> electrical_modes_S_m,thermal_modes_W_m_K,base_heat_modes_W_m3;
    ElectrothermalReducedParameters3D min_parameters,max_parameters;
};
struct ElectrothermalReducedTrainingOptions3D {
    std::size_t maximum_electrical_rank{12},maximum_thermal_rank{16};
    double relative_snapshot_drop{1e-10};
    linalg::SolverOptions electrical_solver{},thermal_solver{};
};
struct ElectrothermalReducedPredictionOptions3D {
    double relative_electrical_residual_tolerance{1e-3};
    double absolute_electrical_residual_tolerance_A{1e-12};
    double relative_thermal_residual_tolerance{1e-3};
    double absolute_thermal_residual_tolerance_W{1e-12};
    double relative_projection_tolerance{1e-9};
};
enum class ElectrothermalReducedStatus3D { Accepted,OutOfDomain,ResidualTooLarge };
struct ElectrothermalReducedPrediction3D {
    ElectrothermalReducedStatus3D status{ElectrothermalReducedStatus3D::OutOfDomain};
    // Out-of-domain fields empty; ResidualTooLarge fields diagnostic only.
    std::vector<double> trial_voltage_V,trial_temperature_rise_K;
    double electrical_residual_A{},electrical_rhs_norm_A{},electrical_limit_A{};
    double thermal_residual_W{},thermal_rhs_norm_W{},thermal_limit_W{};
    double joule_power_W{},terminal_input_power_W{},terminal_outward_current_A{};
    double base_heat_W{},thermal_generated_W{},thermal_constraint_outward_W{};
    double thermal_balance_defect_W{},joule_projection_relative_defect{};
};
class ElectrothermalReducedBasis3D {
public:
    [[nodiscard]] std::size_t electrical_rank()const noexcept{return electrical_basis_.size();}
    [[nodiscard]] std::size_t thermal_rank()const noexcept{return thermal_basis_.size();}
    [[nodiscard]] std::size_t training_samples()const noexcept{return training_samples_;}
    [[nodiscard]] std::size_t stored_double_count()const noexcept;
    [[nodiscard]] double reference_temperature_K()const noexcept{return reference_;}
    [[nodiscard]] ElectrothermalReducedPrediction3D predict(
        const ElectrothermalReducedParameters3D&,const ElectrothermalReducedPredictionOptions3D& options={})const;
private:
    friend ElectrothermalReducedBasis3D train_electrothermal_reduced_basis_3d(
        const ElectrothermalReducedCoupon3D&,const std::vector<ElectrothermalReducedParameters3D>&,
        const ElectrothermalReducedTrainingOptions3D&);
    struct Element {
        fem::Tetrahedron3D nodes;
        std::array<std::array<double,3>,4> gradients;
        double volume{};
    };
    ElectrothermalReducedParameters3D min_,max_;
    std::size_t training_samples_{};
    double reference_{};
    std::vector<bool> electrical_fixed_,thermal_fixed_;
    std::vector<double> lift_;
    std::vector<Element> elements_;
    std::vector<std::vector<double>> electrical_modes_,electrical_basis_,thermal_basis_,base_load_;
    std::vector<linalg::CsrMatrix> electrical_full_,thermal_full_;
    std::vector<std::vector<double>> electrical_reduced_,electrical_lift_rhs_,thermal_reduced_,base_reduced_;
    // Per electrical material mode, thermal reduced mode and pair of
    // electrical basis amplitudes including lifting. Exact offline
    // projected Joule quadratic tensor, no online full solver needed.
    std::vector<std::vector<double>> projected_joule_;
};
// Construct the conventional same-mesh native full stationary one-way problem.
[[nodiscard]] Electrothermal3DProblem make_affine_electrothermal_problem_3d(
    const ElectrothermalReducedCoupon3D&,const ElectrothermalReducedParameters3D&);
// Classical paired Galerkin bases; unit-drive DC snapshots and actual
// coupled thermal snapshots. Online reduced electrical solve -> exact
// quadratic projected Joule load -> reduced thermal solve, then full
// weak residuals from rounded reconstructed fields and direct cell loads.
// No temperature-dependent material, feedback, general error certificate
// or automatic full-order fallback. Bounded nonnegative affine modes only.
[[nodiscard]] ElectrothermalReducedBasis3D train_electrothermal_reduced_basis_3d(
    const ElectrothermalReducedCoupon3D&,const std::vector<ElectrothermalReducedParameters3D>& training,
    const ElectrothermalReducedTrainingOptions3D& options={});
} // namespace toxal::physics
