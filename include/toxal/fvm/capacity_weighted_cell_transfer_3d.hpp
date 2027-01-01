#pragma once
#include "toxal/fvm/conservative_cell_transfer_3d.hpp"
#include <cstddef>
namespace toxal::fvm {
enum class CapacityTransferStatus { Available, WorkBudget, ArithmeticRange };
struct CapacityWeightedTransferOptions {
    std::size_t maximum_cells{1000000}, maximum_overlap_terms{10000000};
};
struct CapacityWeightedTransferResult {
    CapacityTransferStatus status{CapacityTransferStatus::ArithmeticRange};
    std::vector<double> volumetric_capacity, temperature;
    std::size_t overlap_terms{};
    // Relative absolute defects, scaled by the nonnegative source integral.
    // These floating-point diagnostics are not certified error bounds.
    long double relative_capacity_defect{}, relative_energy_defect{};
    long double maximum_local_relative_energy_defect{};
};
// Remap piecewise-constant volumetric heat capacity C>0 and absolute T>=0.
// For each destination cell, C'=average(C), T'=average(C*T)/average(C).
// This conserves the represented integral of C and C*T up to roundoff.
// No physical energy claim beyond the assumed linear constant local C model.
// Invalid geometry, dimensions and nonfinite/nonphysical fields throw.
// Budget or unrepresentable intermediate/output returns no partial field.
[[nodiscard]] CapacityWeightedTransferResult transfer_capacity_weighted_temperature_3d(
    const CartesianCellFaces3D& source_faces,
    const CartesianCellFaces3D& destination_faces,
    std::span<const double> volumetric_capacity,
    std::span<const double> absolute_temperature,
    const CapacityWeightedTransferOptions& options={});
}
