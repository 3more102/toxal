#pragma once

#include "toxal/linalg/csr_matrix.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace toxal::linalg::detail {

// Shared ordered merge for materialized and streamed consumers. The visitor
// sees only canonical nonzero entries and always sees every row boundary.
class CsrCombinationWalker {
public:
    static void validate(const CsrMatrix& a, double sa, const CsrMatrix& b, double sb) {
        if (a.rows_ != b.rows_ || a.columns_ != b.columns_) {
            throw std::invalid_argument("CSR linear combination dimension mismatch.");
        }
        if (!std::isfinite(sa) || !std::isfinite(sb)) {
            throw std::invalid_argument("CSR linear combination scales must be finite.");
        }
    }

    template <class Begin, class Entry, class End>
    static void walk_valid(const CsrMatrix& a, double sa, const CsrMatrix& b, double sb,
                           Begin&& begin, Entry&& entry, End&& end) {
        for (std::size_t row = 0; row < a.rows_; ++row) {
            begin(row);
            std::size_t ia = a.row_offsets_[row];
            std::size_t ib = b.row_offsets_[row];
            const std::size_t ea = a.row_offsets_[row+1U];
            const std::size_t eb = b.row_offsets_[row+1U];
            while (ia < ea || ib < eb) {
                std::size_t column = 0;
                double value = 0.0;
                if (ib == eb || (ia < ea && a.column_indices_[ia] < b.column_indices_[ib])) {
                    column = a.column_indices_[ia];
                    value = sa * a.values_[ia++];
                } else if (ia == ea || b.column_indices_[ib] < a.column_indices_[ia]) {
                    column = b.column_indices_[ib];
                    value = sb * b.values_[ib++];
                } else {
                    column = a.column_indices_[ia];
                    value = sa * a.values_[ia++] + sb * b.values_[ib++];
                }
                if (!std::isfinite(value)) {
                    throw std::overflow_error("CSR linear combination produced a non-finite value.");
                }
                if (value != 0.0) entry(row, column, value);
            }
            end(row);
        }
    }
    // Canonical composition A + scale * (B + C). The rounded inner sum
    // is validated and dropped if zero before the outer combination.
    template <class Begin, class Entry, class End>
    static void walk_nested_valid(const CsrMatrix& a, const CsrMatrix& b,
                                  const CsrMatrix& c, double scale,
                                  Begin&& begin, Entry&& entry, End&& end) {
        const auto absent = a.columns_;
        for (std::size_t row = 0; row < a.rows_; ++row) {
            begin(row);
            auto ia = a.row_offsets_[row], ib = b.row_offsets_[row], ic = c.row_offsets_[row];
            const auto ea = a.row_offsets_[row+1], eb = b.row_offsets_[row+1],
                       ec = c.row_offsets_[row+1];
            while (ia != ea || ib != eb || ic != ec) {
                const auto ca = ia == ea ? absent : a.column_indices_[ia];
                const auto cb = ib == eb ? absent : b.column_indices_[ib];
                const auto cc = ic == ec ? absent : c.column_indices_[ic];
                const auto column = std::min({ca, cb, cc});
                double inner = 0.0;
                if (cb == column && cc == column) inner = b.values_[ib++] + c.values_[ic++];
                else if (cb == column) inner = b.values_[ib++];
                else if (cc == column) inner = c.values_[ic++];
                if (!std::isfinite(inner)) {
                    throw std::overflow_error("CSR linear combination produced a non-finite value.");
                }

                double value = 0.0;
                if (ca == column) {
                    const double first = a.values_[ia++];
                    value = inner != 0.0 ? first + scale * inner : first;
                } else if (inner != 0.0) {
                    value = scale * inner;
                }
                if (!std::isfinite(value)) {
                    throw std::overflow_error("CSR linear combination produced a non-finite value.");
                }
                if (value != 0.0) entry(row, column, value);
            }
            end(row);
        }
    }

};

} // namespace toxal::linalg::detail
