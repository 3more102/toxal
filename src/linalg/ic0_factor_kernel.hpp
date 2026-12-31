#pragma once

#include "toxal/linalg/csr_matrix.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

namespace toxal::linalg::detail {

[[nodiscard]] constexpr bool ic0_u32_fits(std::uint64_t rows, std::uint64_t lower_entries) noexcept {
    constexpr auto limit=std::numeric_limits<std::uint32_t>::max();
    return rows!=0U && rows-1U<=limit && lower_entries<=limit;
}

inline void validate_ic0_rhs(std::size_t dimension, std::span<const double> rhs) {
    if (rhs.size() != dimension ||
        !std::all_of(rhs.begin(), rhs.end(), [](double x) { return std::isfinite(x); })) {
        throw std::invalid_argument("IC(0) needs a finite right-hand side of matching dimension.");
    }
}

// Distinguish an unresolved factor pivot from invalid matrix input.
// Only this failure is eligible for the explicit shifted-CG retry policy.
class Ic0PivotFailure : public std::invalid_argument {
public:
    using std::invalid_argument::invalid_argument;
};

// One kernel for both immutable compact factors and the public native
// factor, retaining the exact duplicate/symmetry checks and FMA order.
template<class Index>
void build_ic0_factor(const CsrMatrix& matrix, std::vector<Index>& row_offsets,
                      std::vector<Index>& columns, std::vector<double>& lower,
                      std::vector<double>& diagonal,
                      double relative_shift = 0.0) {
    if (!std::isfinite(relative_shift) || relative_shift < 0.0 ||
        !std::isfinite(1.0 + relative_shift)) {
        throw std::invalid_argument("IC(0) relative shift must be finite and nonnegative.");
    }
    const auto n = matrix.rows();
    if (n == 0 || n != matrix.columns()) {
        throw std::invalid_argument("IC(0) requires a non-empty square matrix.");
    }
    constexpr double roundoff = std::numeric_limits<double>::epsilon();
    auto scale = matrix.diagonal();
    for (std::size_t i = 0; i < n; ++i) {
        if (!(scale[i] > 0.0) || !std::isfinite(scale[i])) {
            throw std::invalid_argument("IC(0) requires a positive diagonal at row " + std::to_string(i));
        }
        scale[i] = std::sqrt(scale[i]);
    }

    if (matrix.non_zeros() < n) {
        throw std::invalid_argument("IC(0) matrix is missing diagonal entries.");
    }
    const auto off_diagonal_pairs = (matrix.non_zeros() - n) / 2;
    if (n-1U > std::numeric_limits<Index>::max() ||
        off_diagonal_pairs > std::numeric_limits<Index>::max()) {
        throw std::length_error("IC(0) index width cannot represent the lower pattern.");
    }
    row_offsets.assign(n + 1, 0);
    columns.reserve(off_diagonal_pairs);
    lower.reserve(off_diagonal_pairs);
    matrix.for_each_nonzero([&](std::size_t i, std::size_t j, double a) {
        if (i == j) return;
        const double transpose = matrix.at(j, i);
        if (!std::isfinite(a) || !std::isfinite(transpose) || transpose == 0.0 || std::abs(a - transpose) >
            64 * roundoff * std::max(std::abs(a), std::abs(transpose))) {
            throw std::invalid_argument("IC(0) requires symmetric CSR entries at row " + std::to_string(i));
        }
        if (i > j) {
            // Diagonally equilibrate A. Dividing by the smaller root first
            // avoids losing a coupling solely to a large disparity of units.
            lower.push_back((a / std::min(scale[i], scale[j])) / std::max(scale[i], scale[j]));
            columns.push_back(static_cast<Index>(j));
            ++row_offsets[i + 1];
        }
    });
    std::partial_sum(row_offsets.begin(), row_offsets.end(), row_offsets.begin());

    diagonal.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        // Equilibrated A + shift*diag(A) has diagonal 1+shift.
        // No new matrix copy or shifted physical diagonal multiplication.
        double pivot = 1.0 + relative_shift;
        for (auto p = row_offsets[i]; p < row_offsets[i+1]; ++p) {
            const auto j = static_cast<std::size_t>(columns[p]);
            double entry = lower[p];
            // Subtract products only at common, already factored columns.
            auto left = row_offsets[i], right = row_offsets[j];
            while (left < p && right < row_offsets[j+1]) {
                if (columns[left] < columns[right]) {
                    ++left;
                } else if (columns[right] < columns[left]) {
                    ++right;
                } else {
                    entry = std::fma(-lower[left], lower[right], entry);
                    ++left;
                    ++right;
                }
            }
            lower[p] = entry / diagonal[j];
            if (!std::isfinite(lower[p])) {
                throw std::invalid_argument("IC(0) produced a non-finite factor entry.");
            }
            pivot = std::fma(-lower[p], lower[p], pivot);
        }
        if (!(pivot > 32 * roundoff) || !std::isfinite(pivot)) {
            throw Ic0PivotFailure("IC(0) has a non-positive or unresolved pivot at row " + std::to_string(i));
        }
        diagonal[i] = std::sqrt(pivot);
    }

    // Return the factor to the original variables after all row intersections.
    for (std::size_t i = 0; i < n; ++i) {
        diagonal[i] *= scale[i];
        if (!std::isfinite(diagonal[i]) || !(diagonal[i] > 0.0)) {
            throw std::invalid_argument("IC(0) diagonal factor is outside the finite range.");
        }
        for (auto p = row_offsets[i]; p < row_offsets[i+1]; ++p) {
            lower[p] *= scale[i];
            if (!std::isfinite(lower[p])) {
                throw std::invalid_argument("IC(0) lower factor is outside the finite range.");
            }
        }
    }
}

template<class Index>
#if defined(__GNUC__) && !defined(__clang__) && defined(__linux__) && defined(__x86_64__)
[[gnu::always_inline]]
#endif
inline void apply_ic0_factor(const std::vector<Index>& row_offsets,
                      const std::vector<Index>& columns,
                      const std::vector<double>& lower,
                      const std::vector<double>& diagonal,
                      std::span<const double> rhs, std::span<double> result) {
    for (std::size_t i = 0; i < diagonal.size(); ++i) {
        double value = rhs[i];
        for (auto p = row_offsets[i]; p < row_offsets[i+1]; ++p) {
            value = std::fma(-lower[p], result[columns[p]], value);
        }
        result[i] = value / diagonal[i];
        if (!std::isfinite(result[i])) throw std::overflow_error("IC(0) forward solve overflow.");
    }
    // Scatter each known component into the preceding rows for L^T.
    for (std::size_t i = diagonal.size(); i-- > 0;) {
        // All scatter destinations are strictly earlier columns, so this solved
        // component remains invariant for the entire row.
        const double solved = result[i] / diagonal[i];
        result[i] = solved;
        if (!std::isfinite(solved)) throw std::overflow_error("IC(0) backward solve overflow.");
        for (auto p = row_offsets[i]; p < row_offsets[i+1]; ++p) {
            auto& value = result[columns[p]];
            value = std::fma(-lower[p], solved, value);
            if (!std::isfinite(value)) throw std::overflow_error("IC(0) backward update overflow.");
        }
    }
}

} // namespace toxal::linalg::detail
