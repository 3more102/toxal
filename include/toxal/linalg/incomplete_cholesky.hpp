#pragma once

#include "toxal/linalg/csr_matrix.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace toxal::linalg {
namespace detail {
class CgWorkspaceAccess;
}

// Natural-order, zero-fill incomplete Cholesky for a symmetric matrix.
// The lower factor has exactly the input's lower-triangular sparsity pattern.
// Missing diagonal entries, asymmetric patterns/values, and unresolved
// pivots are rejected. The one-argument form applies no reordering, shift,
// or fallback. The two-argument form is an explicit preconditioner shift.
class IncompleteCholesky0 {
public:
    explicit IncompleteCholesky0(const CsrMatrix& matrix);
    // Explicit relative diagonal shift: factor A + shift*diag(A) while
    // preserving the input's sparsity. The input matrix is never changed.
    IncompleteCholesky0(const CsrMatrix& matrix, double relative_shift);

    [[nodiscard]] std::size_t dimension() const noexcept { return diagonal_.size(); }
    [[nodiscard]] std::size_t stored_entries() const noexcept {
        return lower_.size() + dimension();
    }

    // Apply (L L^T)^-1 to a finite right-hand side. A factor is reusable.
    [[nodiscard]] std::vector<double> apply(std::span<const double> rhs) const;

private:
    friend class detail::CgWorkspaceAccess;
    void validate_rhs(std::span<const double> rhs) const;
    void solve_in_place(std::span<double> values) const;

    std::vector<std::size_t> row_offsets_;
    std::vector<std::size_t> columns_;
    std::vector<double> lower_;
    std::vector<double> diagonal_;
};

} // namespace toxal::linalg
