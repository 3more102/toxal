#pragma once

#include "toxal/linalg/csr_matrix.hpp"
#include <cstddef>
#include <span>
#include <vector>

namespace toxal::linalg {

struct IncompleteLu0Diagnostics {
    std::size_t stored_nonzeros{}; // including diagonal slots
    std::size_t modified_pivots{};
    double minimum_relative_pivot{}; // magnitude after guarding, row scaled
    double maximum_multiplier{};    // max |L_ij|, unit diagonal excluded
};

// Natural-order row-equilibrated ILU(0) for nonsymmetric matrices. Stores
// exactly the input nonzero pattern plus diagonal slots; no row pivoting
// or off-diagonal fill. Strict mode rejects absent/tiny pivots. Safeguarded
// mode replaces only a tiny/missing pivot of the preconditioner with a
// signed dimensionless floor (1e-6); it never changes the original matrix.
// Finite nonzero row scales are required. Neither mode guarantees
// nonsingularity or convergence of the actual original system.
class IncompleteLu0 {
public:
    explicit IncompleteLu0(const CsrMatrix& matrix,bool safeguard=false);
    [[nodiscard]] std::size_t dimension() const noexcept {return row_scale_.size();}
    [[nodiscard]] const IncompleteLu0Diagnostics& diagnostics() const noexcept{return diagnostics_;}
    [[nodiscard]] std::vector<double> solve(std::span<const double> rhs) const;
    // Input/output may coincide exactly; other overlapping spans not supported.
    void solve_into(std::span<const double> rhs,std::span<double> output) const;
private:
    std::vector<std::size_t> offsets_,columns_,diagonal_;
    std::vector<double> values_,row_scale_;
    IncompleteLu0Diagnostics diagnostics_;
};

} // namespace toxal::linalg
