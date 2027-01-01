#pragma once
#include "toxal/fvm/capacity_weighted_cell_transfer_3d.hpp"
namespace toxal::fvm {
// Weighted L2 diagnostics for piecewise constant fields on two distinct
// Cartesian grids. Each value is an integral of C*(field difference)^2;
// e.g. for temperature and volumetric heat capacity, units are J*K.
// These are not physical thermal energy or PDE error certificates.
struct ProjectionCellError {
    double projected_field{};
    long double projection_loss{},trial_mismatch{},direct_discrepancy{};
};
struct CapacityProjectionError3D {
    CapacityTransferStatus status{CapacityTransferStatus::ArithmeticRange};
    std::vector<ProjectionCellError> cells;
    std::size_t overlap_terms{};
    long double projection_loss{},trial_mismatch{},direct_discrepancy{};
    // Relative arithmetic defect of the Pythagorean identity, equal to zero
    // for exact capacity-weighted means and exact arithmetic.
    long double relative_identity_defect{};
};
// Source values and arbitrary destination trial values may be signed. C>0.
// Weighted projection mean on each destination cell minimizes the declared
// weighted L2 discrepancy to the source piecewise-constant field. In exact
// arithmetic direct_discrepancy = projection_loss + trial_mismatch.
// Computes centered first moments and centered squares, not E[u^2]-E[u]^2.
// Returns rounded means, measured (not certified) loss/defect estimates.
// Invalid input throws; range/work failures return no partial result.
[[nodiscard]] CapacityProjectionError3D audit_capacity_projection_3d(
    const CartesianCellFaces3D& source_faces,const CartesianCellFaces3D& destination_faces,
    std::span<const double> source_capacity,std::span<const double> source_field,
    std::span<const double> destination_trial,const CapacityWeightedTransferOptions& options={});
}
