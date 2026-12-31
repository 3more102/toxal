#pragma once
#include "toxal/physics/electrothermal_3d.hpp"
#include "toxal/fem/adaptive_diffusion_3d.hpp"
#include <optional>
namespace toxal::physics {
// One-way stationary DC->heat on a shared conforming tetrahedral mesh.
// Each field has its own units, tolerance and optional energy-scaled
// estimator. Independently mark failing fields, union marks before refine.
struct AdaptiveElectrothermalTolerance3D {
    double absolute_tolerance{1e-8};
    double relative_tolerance{.25};
    fem::DiffusionResidualScaling3D scaling{fem::DiffusionResidualScaling3D::Unweighted};
};
struct AdaptiveStationaryElectrothermalOptions3D {
    AdaptiveElectrothermalTolerance3D electrical,thermal;
    double dorfler_theta{.5};
    std::size_t maximum_refinements{8};
    std::size_t maximum_nodes{100000};
    std::size_t maximum_elements{500000};
    // Opt-in partial marking if the full Dörfler union exceeds the exact
    // closure budget. Bounded greedy probes, not an optimal subset search.
    bool allow_budget_limited_marking{false};
    std::size_t maximum_budget_probes{64};
};
enum class AdaptiveStationaryElectrothermalStop3D {
    JointToleranceSatisfied, MaximumRefinements, MeshBudgetReached, NoMark, BudgetSearchLimit
};
struct AdaptiveElectrothermalCycle3D {
    std::size_t nodes{},elements{},electrical_marked{},thermal_marked{},union_marked{};
    std::size_t proposed_nodes{},proposed_elements{};
    double electrical_indicator{},thermal_indicator{};
    double electrical_indicator_over_target{},thermal_indicator_over_target{};
    double electrical_bulk_fraction{},thermal_bulk_fraction{};
    double joule_power_watts{},electrical_current_balance_defect_A{},thermal_energy_balance_defect_W{};
    bool refined{};
    double max_relative_parent_volume_defect{};
    double electrical_cell_source_transfer_relative_defect{};
    double thermal_base_cell_source_transfer_relative_defect{};
    double coarse_joule_transfer_relative_defect{};
    std::size_t requested_union_marked{},requested_nodes{},requested_elements{},budget_probes{};
    bool budget_limited{},budget_search_exhausted{};
    // Fractions of squared indicator mass covered by the actually accepted
    // union. A partial union may be below theta and does not certify tolerance.
    double accepted_electrical_bulk_fraction{},accepted_thermal_bulk_fraction{};
};
struct AdaptiveElectrothermalTransfer3D {
    // Last accepted transfer, for audit/replay; coarse nodal interpolation
    // is diagnostic, not a warm start of the native diffusion solver.
    std::size_t coarse_nodes{},coarse_elements{};
    std::vector<std::array<std::size_t,2>> midpoint_parent_edges;
    std::vector<std::size_t> parent_elements,marked_elements;
    std::vector<double> transferred_electrical_values,transferred_thermal_values;
};
struct AdaptiveStationaryElectrothermalResult3D {
    Electrothermal3DProblem final_problem; // base thermal model, not old Joule-added model
    Electrothermal3DResult final_solution;
    fem::DiffusionResidualIndicators3D electrical_indicators,thermal_indicators;
    double electrical_initial_indicator{},thermal_initial_indicator{};
    double electrical_target_indicator{},thermal_target_indicator{};
    std::vector<AdaptiveElectrothermalCycle3D> cycles;
    std::optional<AdaptiveElectrothermalTransfer3D> last_transfer;
    bool joint_tolerance_satisfied{};
    AdaptiveStationaryElectrothermalStop3D stop_reason{AdaptiveStationaryElectrothermalStop3D::MaximumRefinements};
};
// Refines only when at least one field misses its independent tolerance.
// Exact native closure counts gate output geometry allocation. Recompute
// Joule dissipation on every accepted child mesh; old Joule transfer is
// audited only, never added back to the base thermal source.
// Indicator-based experimental workflow, not certified continuum accuracy.
[[nodiscard]] AdaptiveStationaryElectrothermalResult3D solve_adaptive_stationary_electrothermal_3d(
    const Electrothermal3DProblem&,
    const AdaptiveStationaryElectrothermalOptions3D& ={},
    const linalg::SolverOptions& electrical_options={},
    const linalg::SolverOptions& thermal_options={});
}
