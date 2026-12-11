#pragma once

#include "csr_combination_walker.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace toxal::linalg::detail {

// A canonical input already has sorted, unique, finite, nonzero entries.
// Filtering rows/columns therefore needs no triplet staging or reduction.
class CsrDirichletProjection {
public:
    struct CombinedProjection {
        CsrMatrix system;
        CsrMatrix reactions; // Contiguous rows of the original prescribed DOFs.
        std::vector<Triplet> boundary_couplings;
    };

    // Construct the projected system and the original prescribed rows
    // directly, without holding the full unconstrained union.
    [[nodiscard]] static CombinedProjection combine(
        const CsrMatrix& a, double sa, const CsrMatrix& b, double sb,
        const std::vector<bool>& constrained
    ) {
        CsrCombinationWalker::validate(a, sa, b, sb);
        return project_ordered(a, constrained, [&](auto&& begin, auto&& entry, auto&& end) {
            CsrCombinationWalker::walk_valid(a, sa, b, sb, begin, entry, end);
        });
    }

    [[nodiscard]] static CombinedProjection combine_nested(
        const CsrMatrix& a, const CsrMatrix& b, const CsrMatrix& c, double scale,
        const std::vector<bool>& constrained
    ) {
        CsrCombinationWalker::validate(b, 1.0, c, 1.0);
        CsrCombinationWalker::validate(a, 1.0, b, scale);
        return project_ordered(a, constrained, [&](auto&& begin, auto&& entry, auto&& end) {
            CsrCombinationWalker::walk_nested_valid(a, b, c, scale, begin, entry, end);
        });
    }

private:
    template<class Walk>
    [[nodiscard]] static CombinedProjection project_ordered(
        const CsrMatrix& first, const std::vector<bool>& constrained, Walk&& walk
    ) {
        const auto n = first.rows_;
        if (first.columns_ != n || constrained.size() != n) {
            throw std::invalid_argument("CSR projection requires a matching square matrix.");
        }
        CombinedProjection result;
        auto& system = result.system;
        auto& reactions = result.reactions;
        auto& edges = result.boundary_couplings;
        const auto append_checked = [](std::size_t& count, std::size_t max) {
            if (count == max) {
                throw std::length_error("Transient 3D constrained matrix is too large.");
            }
            ++count;
        };
        const auto max_entries = std::min(system.values_.max_size(), system.column_indices_.max_size());
        std::size_t kept = 0, fixed = 0, reaction_entries = 0, crossings = 0;
        // First pass validates every coefficient, including rows later
        // replaced by identity. Reserve exact sizes, then replay the merge.
        walk(
            [&](auto row) {
                if (constrained[row]) {
                    append_checked(kept, max_entries);
                    ++fixed;
                }
            },
            [&](auto row, auto column, double) {
                if (constrained[row]) append_checked(reaction_entries, max_entries);
                else if (constrained[column]) append_checked(crossings, edges.max_size());
                else append_checked(kept, max_entries);
            }, [](auto) {});
        const auto initialize = [](CsrMatrix& m, std::size_t rows,
                                   std::size_t columns, std::size_t entries) {
            m.rows_ = rows;
            m.columns_ = columns;
            m.row_offsets_.reserve(rows+1U);
            m.row_offsets_.push_back(0U);
            m.column_indices_.reserve(entries);
            m.values_.reserve(entries);
        };
        initialize(system, n, n, kept);
        initialize(reactions, fixed, n, reaction_entries);
        edges.reserve(crossings);
        const auto append = [](CsrMatrix& m, std::size_t column, double value) {
            m.column_indices_.push_back(column);
            m.values_.push_back(value);
        };
        walk(
            [&](auto row) { if (constrained[row]) append(system, row, 1.0); },
            [&](auto row, auto column, double value) {
                if (constrained[row]) append(reactions, column, value);
                else if (constrained[column]) edges.push_back({row, column, value});
                else append(system, column, value);
            },
            [&](auto row) {
                if (constrained[row]) reactions.row_offsets_.push_back(reactions.values_.size());
                system.row_offsets_.push_back(system.values_.size());
            });
        return result;
    }

public:
    [[nodiscard]] static std::pair<CsrMatrix, std::vector<Triplet>> apply(
        const CsrMatrix& input, const std::vector<bool>& constrained
    ) {
        const auto n = input.rows_;
        if (input.columns_ != n || constrained.size() != n) {
            throw std::invalid_argument("CSR projection requires a matching square matrix.");
        }
        if (std::none_of(constrained.begin(), constrained.end(), [](bool value) { return value; })) {
            return {input, {}};
        }

        const auto walk = [&](auto&& identity, auto&& interior, auto&& boundary, auto&& end_row) {
            for (std::size_t row = 0; row < n; ++row) {
                if (constrained[row]) {
                    identity(row);
                } else {
                    for (auto i = input.row_offsets_[row]; i < input.row_offsets_[row+1U]; ++i) {
                        const auto col = input.column_indices_[i];
                        if (constrained[col]) boundary(row, col, i);
                        else interior(col, i);
                    }
                }
                end_row(row);
            }
        };
        CsrMatrix projected;
        projected.rows_ = n;
        projected.columns_ = n;
        std::vector<Triplet> couplings;
        std::size_t fixed = 0, kept = 0, crossing = 0;
        walk([&](auto) { ++fixed; }, [&](auto, auto) { ++kept; },
             [&](auto, auto, auto) { ++crossing; }, [](auto) {});
        if (fixed > projected.values_.max_size() ||
            kept > projected.values_.max_size() - fixed ||
            fixed > projected.column_indices_.max_size() ||
            kept > projected.column_indices_.max_size() - fixed ||
            crossing > couplings.max_size()) {
            throw std::length_error("Transient 3D constrained matrix is too large.");
        }
        projected.row_offsets_.resize(n+1U);
        projected.column_indices_.reserve(kept+fixed);
        projected.values_.reserve(kept+fixed);
        couplings.reserve(crossing);
        const auto append = [&](std::size_t col, double value) {
            projected.column_indices_.push_back(col);
            projected.values_.push_back(value);
        };
        walk([&](auto row) { append(row, 1.0); },
             [&](auto col, auto index) { append(col, input.values_[index]); },
             [&](auto row, auto col, auto index) {
                 couplings.push_back({row, col, input.values_[index]});
             },
             [&](auto row) { projected.row_offsets_[row+1U] = projected.values_.size(); });
        return {std::move(projected), std::move(couplings)};
    }
};

} // namespace toxal::linalg::detail
