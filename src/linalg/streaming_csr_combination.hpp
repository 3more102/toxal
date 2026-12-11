#pragma once

#include "csr_combination_walker.hpp"
#include "csr_row_dot.hpp"

namespace toxal::linalg::detail {

inline void validate_streamed_csr_combination(
    const CsrMatrix& a, double sa, const CsrMatrix& b, double sb
) {
    CsrCombinationWalker::validate(a, sa, b, sb);
    CsrCombinationWalker::walk_valid(a, sa, b, sb, [](auto) {},
        [](auto, auto, double) {}, [](auto) {});
}

[[nodiscard]] inline std::vector<double> multiply_streamed_csr_combination(
    const CsrMatrix& a, double sa, const CsrMatrix& b, double sb,
    std::span<const double> state
) {
    CsrCombinationWalker::validate(a, sa, b, sb);
    if (state.size() != a.columns()) {
        throw std::invalid_argument("CSR matrix-vector dimension mismatch.");
    }
    std::vector<double> result(a.rows());
    // Row storage is reused; even the exact fallback sees precisely the
    // canonical rounded merged coefficients and ascending column order.
    std::vector<double> values;
    std::vector<std::size_t> columns;
    CsrCombinationWalker::walk_valid(a, sa, b, sb, [](auto) {},
        [&](auto, std::size_t column, double value) {
            columns.push_back(column);
            values.push_back(value);
        },
        [&](std::size_t row) {
            result[row] = canonical_csr_row_dot(values, columns, state);
            values.clear();
            columns.clear();
        });
    return result;
}

inline void validate_streamed_csr_nested_sum(
    const CsrMatrix& a, const CsrMatrix& b, const CsrMatrix& c, double scale
) {
    CsrCombinationWalker::validate(b, 1.0, c, 1.0);
    CsrCombinationWalker::validate(a, 1.0, b, scale);
    CsrCombinationWalker::walk_nested_valid(a, b, c, scale, [](auto) {},
        [](auto, auto, double) {}, [](auto) {});
}

[[nodiscard]] inline std::vector<double> multiply_streamed_csr_nested_sum(
    const CsrMatrix& a, const CsrMatrix& b, const CsrMatrix& c, double scale,
    std::span<const double> state
) {
    CsrCombinationWalker::validate(b, 1.0, c, 1.0);
    CsrCombinationWalker::validate(a, 1.0, b, scale);
    if (state.size() != a.columns()) {
        throw std::invalid_argument("CSR matrix-vector dimension mismatch.");
    }
    std::vector<double> result(a.rows());
    std::vector<double> values;
    std::vector<std::size_t> columns;
    CsrCombinationWalker::walk_nested_valid(a, b, c, scale, [](auto) {},
        [&](auto, std::size_t column, double value) {
            columns.push_back(column);
            values.push_back(value);
        },
        [&](std::size_t row) {
            result[row] = canonical_csr_row_dot(values, columns, state);
            values.clear();
            columns.clear();
        });
    return result;
}

} // namespace toxal::linalg::detail
