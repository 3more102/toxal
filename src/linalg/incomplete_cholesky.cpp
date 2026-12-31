#include "toxal/linalg/incomplete_cholesky.hpp"
#include "ic0_factor_kernel.hpp"

namespace toxal::linalg {

IncompleteCholesky0::IncompleteCholesky0(const CsrMatrix& matrix) {
    detail::build_ic0_factor(matrix, row_offsets_, columns_, lower_, diagonal_);
}

IncompleteCholesky0::IncompleteCholesky0(const CsrMatrix& matrix, double relative_shift) {
    detail::build_ic0_factor(matrix, row_offsets_, columns_, lower_, diagonal_, relative_shift);
}

void IncompleteCholesky0::validate_rhs(std::span<const double> rhs) const {
    detail::validate_ic0_rhs(dimension(), rhs);
}

std::vector<double> IncompleteCholesky0::apply(std::span<const double> rhs) const {
    validate_rhs(rhs);
    std::vector<double> result(rhs.begin(), rhs.end());
    solve_in_place(result);
    return result;
}

void IncompleteCholesky0::solve_in_place(std::span<double> result) const {
    detail::apply_ic0_factor(row_offsets_, columns_, lower_, diagonal_, result, result);
}

} // namespace toxal::linalg
