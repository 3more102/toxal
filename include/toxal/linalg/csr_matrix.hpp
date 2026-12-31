#pragma once

#include <cstddef>
#include <span>
#include <vector>

namespace toxal::linalg {

namespace detail {
class StreamingCsrBuilder;
class OrderedCsrBuilder;
class CsrDirichletProjection;
class CsrCombinationWalker;
class CsrWorkspaceAccess;
}

struct Triplet {
    std::size_t row{};
    std::size_t column{};
    double value{};
};

struct CsrParallelMatvecResult {
    std::vector<double> values;
    // Contiguous partition boundaries, starting at zero and ending at
    // rows(). Each adjacent pair corresponds to one participating worker
    // (the calling thread participates). Empty matrix: {0}, zero workers.
    std::vector<std::size_t> row_boundaries;
    [[nodiscard]] std::size_t workers_used() const noexcept {
        return row_boundaries.empty() ? 0U : row_boundaries.size() - 1U;
    }
};

class CsrMatrix {
public:
    // Canonical columns, with duplicate contributions accumulated in input
    // order. Apply the drop tolerance only after the complete sum.
    [[nodiscard]] static CsrMatrix from_triplets(
        std::size_t rows,
        std::size_t columns,
        const std::vector<Triplet>& entries,
        double drop_tolerance = 0.0
    );

    [[nodiscard]] std::size_t rows() const noexcept;
    [[nodiscard]] std::size_t columns() const noexcept;
    [[nodiscard]] std::size_t non_zeros() const noexcept;

    // Exact identity of canonical CSR dimensions, sparsity pattern and values.
    // Compares the storage arrays directly in O(rows + nnz).
    [[nodiscard]] bool exactly_equal(const CsrMatrix& other) const noexcept;

    // Ordinary rows use a binary64 fast path. Finite-input rows whose result
    // is non-finite, subnormal, or zero despite nonzero factors are recomputed
    // with exact product accumulation. Non-finite vector entries propagate IEEE.
    [[nodiscard]] std::vector<double> multiply(
        std::span<const double> vector
    ) const;

    // Explicit bounded CPU parallel multiplication. requested_workers must
    // be in [1,32]; small workloads and non-nearest floating rounding use
    // the serial path. Independent complete rows retain the exact same
    // arithmetic and IEEE policy as multiply(), with deterministic
    // row+nonzero work partitions. The matrix and input must remain
    // immutable during the call. No persistent threads or GPU; worker
    // exceptions are rethrown after joining. Floating-point exception flags
    // from other threads are not aggregated into the caller.
    [[nodiscard]] CsrParallelMatvecResult multiply_parallel(
        std::span<const double> vector, std::size_t requested_workers
    ) const;

    // Identical numeric policy to multiply(), without evaluating other rows.
    [[nodiscard]] double multiply_row(std::size_t row, std::span<const double> vector) const;

    [[nodiscard]] double at(std::size_t row, std::size_t column) const;
    [[nodiscard]] std::vector<double> diagonal() const;

    // Sparse linear combination; merges sorted CSR rows in O(nnz(A)+nnz(B)).
    [[nodiscard]] static CsrMatrix linear_combination(
        const CsrMatrix& a, double scale_a,
        const CsrMatrix& b, double scale_b
    );

    template <class Visitor>
    void for_each_nonzero(Visitor&& visit) const {
        for (std::size_t row = 0; row < rows_; ++row) {
            for (std::size_t index = row_offsets_[row];
                 index < row_offsets_[row + 1]; ++index) {
                visit(row, column_indices_[index], values_[index]);
            }
        }
    }

private:
    friend class detail::StreamingCsrBuilder;
    friend class detail::OrderedCsrBuilder;
    friend class detail::CsrDirichletProjection;
    friend class detail::CsrCombinationWalker;
    friend class detail::CsrWorkspaceAccess;

    void multiply_rows_unchecked(
        std::size_t first_row, std::span<const double> vector,
        std::span<double> result) const;

    std::size_t rows_{};
    std::size_t columns_{};
    std::vector<std::size_t> row_offsets_;
    std::vector<std::size_t> column_indices_;
    std::vector<double> values_;
};

} // namespace toxal::linalg
