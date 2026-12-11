#pragma once

#include "toxal/linalg/csr_matrix.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace toxal::linalg::detail {

// For exclusive row-major producers that already know canonical column
// order and a structural nonzero bound. Write straight to CSR; no row
// bins, triplets, duplicate reduction, or second coefficient assembly.
class OrderedCsrBuilder {
public:
    OrderedCsrBuilder(std::size_t rows, std::size_t columns, std::size_t upper_nonzeros)
        : bound_(upper_nonzeros) {
        if (rows >= matrix_.row_offsets_.max_size() ||
            upper_nonzeros > std::min(matrix_.column_indices_.max_size(), matrix_.values_.max_size()))
            throw std::length_error("Ordered CSR storage exceeds vector limits.");
        matrix_.rows_ = rows;
        matrix_.columns_ = columns;
        matrix_.row_offsets_.resize(rows + 1);
        matrix_.column_indices_.reserve(upper_nonzeros);
        matrix_.values_.reserve(upper_nonzeros);
    }

    void add(std::size_t column, double value) {
        if (row_ >= matrix_.rows_ || column >= matrix_.columns_)
            throw std::out_of_range("Ordered CSR entry is outside matrix dimensions.");
        if (has_column_ && column <= last_column_)
            throw std::invalid_argument("Ordered CSR columns must be strictly increasing.");
        if (!std::isfinite(value))
            throw std::invalid_argument("Ordered CSR coefficients must be finite.");
        if (value != 0.0) {
            if (matrix_.values_.size() == bound_)
                throw std::length_error("Ordered CSR exceeded its nonzero bound.");
            matrix_.column_indices_.push_back(column);
            matrix_.values_.push_back(value);
        }
        has_column_ = true;
        last_column_ = column;
    }

    void end_row() {
        if (row_ >= matrix_.rows_)
            throw std::out_of_range("All ordered CSR rows are already closed.");
        matrix_.row_offsets_[++row_] = matrix_.values_.size();
        has_column_ = false;
    }

    [[nodiscard]] CsrMatrix finish() && {
        if (row_ != matrix_.rows_)
            throw std::logic_error("Ordered CSR requires every row to be closed.");
        return std::move(matrix_);
    }

private:
    CsrMatrix matrix_;
    std::size_t bound_{}, row_{}, last_column_{};
    bool has_column_{};
};

} // namespace toxal::linalg::detail
