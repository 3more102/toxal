#pragma once
#include "toxal/fvm/capacity_weighted_cell_transfer_3d.hpp"
namespace toxal::fvm {
struct WeightedCellApplyResult {
    CapacityTransferStatus status{CapacityTransferStatus::ArithmeticRange};
    std::vector<double> field;
};
// Reusable sparse operator P_{di}=w_di/M_d, w_di=C_i|D_d ∩ S_i|,
// where M_d=sum_i w_di. For fixed positive source capacity and grids,
// forward(v)=P v; transpose(g)=P^T g (Euclidean gradient pullback);
// weighted_adjoint(v)=M_s^-1 P^T M_d v (capacity-mass inner product).
// All quantities are finite represented piecewise-constant cell models.
// Numeric duality to roundoff, not a rigorous interval or physical guarantee.
class WeightedCellOperator3D {
public:
    [[nodiscard]] static WeightedCellOperator3D build(
        const CartesianCellFaces3D& source_faces,const CartesianCellFaces3D& destination_faces,
        std::span<const double> source_capacity,const CapacityWeightedTransferOptions& options={});
    [[nodiscard]] CapacityTransferStatus status()const noexcept{return status_;}
    [[nodiscard]] std::size_t overlap_terms()const noexcept{return indices_.size();}
    [[nodiscard]] std::span<const long double> source_mass()const noexcept{return source_mass_;}
    [[nodiscard]] std::span<const long double> destination_mass()const noexcept{return destination_mass_;}
    // Relative discrepancy between geometric source mass and sum of overlap
    // masses in each column; a measured roundoff diagnostic, not a bound.
    [[nodiscard]] long double maximum_column_mass_defect()const noexcept{return max_column_defect_;}
    [[nodiscard]] WeightedCellApplyResult forward(std::span<const double> source_field)const;
    [[nodiscard]] WeightedCellApplyResult transpose(std::span<const double> destination_gradient)const;
    [[nodiscard]] WeightedCellApplyResult weighted_adjoint(std::span<const double> destination_field)const;
private:
    CapacityTransferStatus status_{CapacityTransferStatus::ArithmeticRange};
    std::vector<std::size_t> offsets_,indices_;
    std::vector<long double> mass_,source_mass_,destination_mass_;
    long double max_column_defect_{};
    [[nodiscard]] WeightedCellApplyResult reverse(std::span<const double>,bool weighted)const;
};
}
