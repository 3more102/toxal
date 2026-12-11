#include "toxal/linalg/csr_matrix.hpp"
#include "csr_row_dot.hpp"
#include "csr_combination_walker.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace toxal::linalg {

CsrMatrix CsrMatrix::from_triplets(
    const std::size_t rows,
    const std::size_t columns,
    const std::vector<Triplet>& entries,
    const double drop_tolerance
) {
    if (!std::isfinite(drop_tolerance) || drop_tolerance < 0.0) {
        throw std::invalid_argument("CSR drop tolerance must be finite and non-negative.");
    }

    CsrMatrix matrix;
    matrix.rows_ = rows;
    matrix.columns_ = columns;
    if (rows >= matrix.row_offsets_.max_size()) {
        throw std::length_error("CSR row offsets exceed the supported size.");
    }

    bool ordered = true;
    const Triplet* previous = nullptr;
    for (const Triplet& entry : entries) {
        if (entry.row >= rows || entry.column >= columns) {
            throw std::out_of_range("CSR triplet index is outside matrix dimensions.");
        }
        if (!std::isfinite(entry.value)) {
            throw std::invalid_argument("CSR triplet value must be finite.");
        }
        if (previous && (entry.row < previous->row ||
                         (entry.row == previous->row && entry.column < previous->column))) {
            ordered = false;
        }
        previous = &entry;
    }

    // Ordered input needs no copy. Otherwise stably bucket *indices* by row,
    // then sort within each row, using original index to keep equal column
    // contributions in caller order. This reproduces duplicate rounding
    // without allocating a tree node per distinct coefficient.
    std::vector<std::size_t> order;
    if (!ordered) {
        std::vector<std::size_t> row_start(rows + 1, 0);
        for (const auto& entry : entries) {
            ++row_start[entry.row + 1];
        }
        std::partial_sum(row_start.begin(), row_start.end(), row_start.begin());
        order.resize(entries.size());
        {
            auto next = row_start;
            for (std::size_t i = 0; i < entries.size(); ++i) {
                order[next[entries[i].row]++] = i;
            }
        }
        for (std::size_t row = 0; row < rows; ++row) {
            const auto count = row_start[row + 1] - row_start[row];
            if (count < 2) continue;
            auto indices = std::span(order).subspan(row_start[row], count);
            std::sort(indices.begin(), indices.end(), [&](std::size_t i, std::size_t j) {
                const auto ci = entries[i].column;
                const auto cj = entries[j].column;
                return ci == cj ? i < j : ci < cj;
            });
        }
    }

    matrix.row_offsets_.resize(rows + 1, 0);
    const auto assemble = [&](const auto& at_index) {
        std::size_t next = 0;
        for (std::size_t row = 0; row < rows; ++row) {
            while (next < entries.size() && at_index(next).row == row) {
                const auto column = at_index(next).column;
                double accumulated = 0.0;
                do {
                    accumulated += at_index(next++).value;
                    if (!std::isfinite(accumulated)) {
                        throw std::overflow_error("CSR duplicate accumulation produced a non-finite value.");
                    }
                } while (next < entries.size() && at_index(next).row == row &&
                         at_index(next).column == column);
                if (std::abs(accumulated) > drop_tolerance) {
                    matrix.column_indices_.push_back(column);
                    matrix.values_.push_back(accumulated);
                }
            }
            matrix.row_offsets_[row + 1] = matrix.values_.size();
        }
    };
    if (ordered) {
        assemble([&](std::size_t i) -> const Triplet& { return entries[i]; });
    } else {
        assemble([&](std::size_t i) -> const Triplet& { return entries[order[i]]; });
    }

    return matrix;
}

std::size_t CsrMatrix::rows() const noexcept {
    return rows_;
}

std::size_t CsrMatrix::columns() const noexcept {
    return columns_;
}

std::size_t CsrMatrix::non_zeros() const noexcept {
    return values_.size();
}

bool CsrMatrix::exactly_equal(const CsrMatrix& other) const noexcept {
    return rows_ == other.rows_ && columns_ == other.columns_ &&
        row_offsets_ == other.row_offsets_ &&
        column_indices_ == other.column_indices_ && values_ == other.values_;
}

std::vector<double> CsrMatrix::multiply(const std::span<const double> vector) const {
    if (vector.size() != columns_) {
        throw std::invalid_argument("CSR matrix-vector dimension mismatch.");
    }

    std::vector<double> result(rows_, 0.0);
    multiply_rows_unchecked(0U, vector, result);
    return result;
}

double CsrMatrix::multiply_row(
    const std::size_t row, const std::span<const double> vector
) const {
    if (row >= rows_) {
        throw std::out_of_range("CSR row is outside matrix dimensions.");
    }
    if (vector.size() != columns_) {
        throw std::invalid_argument("CSR matrix-vector dimension mismatch.");
    }
    double result = 0.0;
    multiply_rows_unchecked(row, vector, std::span<double>(&result, 1U));
    return result;
}

void CsrMatrix::multiply_rows_unchecked(
    const std::size_t first_row, const std::span<const double> vector,
    const std::span<double> result
) const {
    for (std::size_t offset = 0; offset < result.size(); ++offset) {
        const std::size_t row = first_row + offset;
        const std::size_t begin = row_offsets_[row];
        const std::size_t count = row_offsets_[row + 1U] - begin;
        result[offset] = detail::canonical_csr_row_dot(
            std::span(values_).subspan(begin, count),
            std::span(column_indices_).subspan(begin, count), vector);
    }
}

double CsrMatrix::at(const std::size_t row, const std::size_t column) const {
    if (row >= rows_ || column >= columns_) {
        throw std::out_of_range("CSR matrix index is outside matrix dimensions.");
    }

    const auto begin = column_indices_.begin() + static_cast<std::ptrdiff_t>(row_offsets_[row]);
    const auto end = column_indices_.begin() + static_cast<std::ptrdiff_t>(row_offsets_[row + 1]);
    const auto iterator = std::lower_bound(begin, end, column);

    if (iterator == end || *iterator != column) {
        return 0.0;
    }

    const auto offset = static_cast<std::size_t>(std::distance(column_indices_.begin(), iterator));
    return values_[offset];
}

std::vector<double> CsrMatrix::diagonal() const {
    const std::size_t diagonal_size = std::min(rows_, columns_);
    std::vector<double> result(diagonal_size, 0.0);

    for (std::size_t index = 0; index < diagonal_size; ++index) {
        result[index] = at(index, index);
    }
    return result;
}

CsrMatrix CsrMatrix::linear_combination(
    const CsrMatrix& a, const double scale_a,
    const CsrMatrix& b, const double scale_b
) {
    detail::CsrCombinationWalker::validate(a, scale_a, b, scale_b);
    CsrMatrix result;
    result.rows_ = a.rows_;
    result.columns_ = a.columns_;
    // Count only surviving entries: a union-size bound can still grossly
    // overallocate when large overlapping terms cancel or a scale is zero.
    // Using the same merge for both passes preserves arithmetic and ordering.
    result.row_offsets_.reserve(result.rows_ + 1U);
    result.row_offsets_.push_back(0U);
    const auto limit = std::min(result.column_indices_.max_size(), result.values_.max_size());
    std::size_t entries = 0;
    detail::CsrCombinationWalker::walk_valid(a, scale_a, b, scale_b,
        [](auto) {},
        [&](auto, auto, double) {
            if (entries == limit) {
                throw std::length_error("CSR linear combination has too many nonzeros.");
            }
            ++entries;
        },
        [](auto) {});
    result.column_indices_.reserve(entries);
    result.values_.reserve(entries);
    detail::CsrCombinationWalker::walk_valid(a, scale_a, b, scale_b,
        [](auto) {},
        [&](auto, auto column, double value) {
            result.column_indices_.push_back(column);
            result.values_.push_back(value);
        },
        [&](auto) { result.row_offsets_.push_back(result.values_.size()); });
    return result;
}

} // namespace toxal::linalg
