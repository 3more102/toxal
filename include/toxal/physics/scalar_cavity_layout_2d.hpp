#pragma once

#include "toxal/physics/scalar_optical_cavity_2d.hpp"
#include <span>
#include <string>

namespace toxal::optics {

enum class ScalarCavityLayoutObjective { MinimizeEigenvalue, MatchEigenvalue };
struct ScalarCavityLayoutOptions2D {
    double low_permittivity{1.},high_permittivity{4.};
    double high_material_area_fraction{.5}; // physical area-weighted continuous density
    std::vector<std::size_t> cell_groups; // empty gives one group per triangle
    std::vector<double> initial_group_densities; // empty gives uniform fraction
    std::size_t mode_index{}; // ascending computed Ritz mode, not certified global ordering
    ScalarCavityLayoutObjective objective{ScalarCavityLayoutObjective::MinimizeEigenvalue};
    double target_scaled_eigenvalue{1.}; // used by MatchEigenvalue
    double min_relative_gap{1e-3}; // against both computed neighbors when present
    std::size_t max_iterations{60},max_line_search_trials{24};
    double projected_tolerance{1e-6};
};
struct ScalarCavityLayoutEvaluation2D {
    double scaled_eigenvalue{},objective{},relative_gap{},relative_original_residual{};
    std::vector<double> gradient; // derivative wrt group density
    std::vector<double> nodal_field;
    std::size_t operator_applications{},linear_iterations{};
};
enum class ScalarCavityLayoutStop2D {ProjectedStationary,IterationLimit,LineSearchFailed};
struct ScalarCavityLayoutTrial2D {
    std::size_t iteration{},backtrack{};
    double step{},scaled_eigenvalue{},objective{},relative_gap{},area_fraction{};
    bool accepted{},gap_rejected{};
    std::vector<double> densities;
};
struct ScalarCavityLayoutResult2D {
    std::vector<double> group_densities,group_area_weights,cell_densities;
    ScalarCavityLayoutEvaluation2D evaluation;
    ScalarCavityLayoutStop2D stop_reason{ScalarCavityLayoutStop2D::IterationLimit};
    std::vector<ScalarCavityLayoutTrial2D> trials;
    std::size_t evaluations{},accepted_steps{},operator_applications{},linear_iterations{};
    double projected_residual{};
};

// Fixed scalar closed Dirichlet cavity. Continuous permittivity interpolation.
// Only a converged, separated computed Ritz mode may be differentiated.
// Eigen controls must permit mode_index+2 modes; only those required are solved.
// Derivative uses exact P1 consistent mass integration and modal normalization.
[[nodiscard]] ScalarCavityLayoutEvaluation2D evaluate_scalar_cavity_layout_2d(
    const fem::TriangleMesh2D& mesh,std::span<const double> group_densities,
    const ScalarCavityLayoutOptions2D& layout,
    const linalg::SparseSymmetricEigenOptions& eigen_options={});

// Physical-area equality and box constraints, projected Armijo descent.
// Near-degenerate trial modes are rejected. Local continuous scalar model,
// no binary layout, manufacturability, vector/full-wave or global optimum claim.
[[nodiscard]] ScalarCavityLayoutResult2D optimize_scalar_cavity_layout_2d(
    const fem::TriangleMesh2D& mesh,const ScalarCavityLayoutOptions2D& layout,
    const linalg::SparseSymmetricEigenOptions& eigen_options={});


// Explicit finite uncertainty scenario. Realized area differs through a
// declared affine bias toward density 0 or 1, not a manufacturing model.
struct ScalarCavityLayoutScenario2D {
    double low_permittivity{},high_permittivity{},realized_area_fraction{};
};
struct RobustScalarCavityLayoutOptions2D {
    ScalarCavityLayoutOptions2D nominal;
    std::vector<ScalarCavityLayoutScenario2D> scenarios;
    double smoothing_temperature{.01}; // objective units, not physical T
    std::size_t maximum_scenario_evaluations{4096};
};
struct RobustScalarCavityScenarioResult2D {
    double scaled_eigenvalue{},objective{},relative_gap{},original_residual{};
    double realized_area_fraction{},density_derivative{};
    std::size_t operator_applications{},linear_iterations{};
};
struct RobustScalarCavityLayoutEvaluation2D {
    double smooth_max_objective{},worst_objective{},smooth_excess_bound{};
    std::size_t worst_scenario{};
    std::vector<RobustScalarCavityScenarioResult2D> scenarios;
    std::vector<double> gradient; // nominal density derivative
};
enum class RobustScalarCavityLayoutStop2D {
    ProjectedStationary,IterationLimit,LineSearchFailed,ScenarioBudgetReached
};
struct RobustScalarCavityLayoutTrial2D {
    std::size_t iteration{},backtrack{};
    double step{},smooth_max_objective{},worst_objective{},nominal_area_fraction{};
    bool accepted{},gap_rejected{};
    std::vector<double> nominal_densities,scenario_objectives;
};
struct RobustScalarCavityLayoutResult2D {
    std::vector<double> nominal_densities,group_area_weights;
    RobustScalarCavityLayoutEvaluation2D evaluation;
    RobustScalarCavityLayoutStop2D stop_reason{RobustScalarCavityLayoutStop2D::IterationLimit};
    std::vector<RobustScalarCavityLayoutTrial2D> trials;
    double projected_residual{};
    std::size_t scenario_evaluations{},accepted_steps{},operator_applications{},linear_iterations{};
};
// Stable log-sum-exp over a finite declared scenario set (unweighted).
// max J <= smooth objective <= max J + temperature*log(scenario count).
// All selected scalar Ritz modes must converge and be separated.
// No distribution claim, global optimum, fabrication or vector physics.
[[nodiscard]] RobustScalarCavityLayoutEvaluation2D evaluate_robust_scalar_cavity_layout_2d(
    const fem::TriangleMesh2D&,std::span<const double> nominal_densities,
    const RobustScalarCavityLayoutOptions2D&,const linalg::SparseSymmetricEigenOptions& ={});
[[nodiscard]] RobustScalarCavityLayoutResult2D optimize_robust_scalar_cavity_layout_2d(
    const fem::TriangleMesh2D&,const RobustScalarCavityLayoutOptions2D&,
    const linalg::SparseSymmetricEigenOptions& ={});

// Continuous Cartesian uncertainty box under the same affine-area bias law
// used by finite robust layout scenarios. Every possible low epsilon must be
// strictly below every possible high epsilon. This makes the exact discrete
// ordered eigenvalues monotone in each of the three parameters.
struct ScalarCavityUncertaintyBox2D {
    ScalarCavityLayoutScenario2D minimum,maximum;
    double acceptable_min_scaled_eigenvalue{},acceptable_max_scaled_eigenvalue{};
    double numerical_relative_guard{1e-6}; // policy padding, NOT a rigorous error bound
};
enum class ScalarCavityBoxScreenStatus2D {
    ScreenedInsideWindow, EndpointOutsideWindow, GuardBand, UnresolvedEndpoint
};
struct ScalarCavityBoxEndpoint2D {
    ScalarCavityLayoutScenario2D scenario;
    double scaled_eigenvalue{},relative_gap{},original_residual{};
    double realized_area_fraction{};
    std::size_t operator_applications{},linear_iterations{};
    bool resolved{};
    std::string diagnostic;
};
struct ScalarCavityBoxScreen2D {
    static constexpr unsigned evidence_version=1;
    ScalarCavityBoxScreenStatus2D status{ScalarCavityBoxScreenStatus2D::UnresolvedEndpoint};
    ScalarCavityBoxEndpoint2D minimum_eigenvalue_corner,maximum_eigenvalue_corner;
    // Absent if either numerical endpoint is unresolved or ordered backwards.
    std::optional<double> padded_min_scaled_eigenvalue,padded_max_scaled_eigenvalue;
    std::size_t endpoint_solve_attempts{};
};
// Exactly two corner solves, independent of parameter grid density. The
// min-max theorem applies to the exact ordered discrete eigenvalue, including
// interior crossings; the returned numerical Ritz screen is NOT a certified
// spectral enclosure, physical uncertainty guarantee or mode identity proof.
// Malformed inputs throw; numerical failure yields an unresolved status.
[[nodiscard]] ScalarCavityBoxScreen2D screen_scalar_cavity_uncertainty_box_2d(
    const fem::TriangleMesh2D&,std::span<const double> nominal_densities,
    const ScalarCavityLayoutOptions2D&,const ScalarCavityUncertaintyBox2D&,
    const linalg::SparseSymmetricEigenOptions& ={});

} // namespace toxal::optics
