#pragma once

#include "toxal/linalg/conjugate_gradient.hpp"
#include "compact_ic0_factor.hpp"

#include <memory>
#include <optional>

namespace toxal::linalg::detail {

// Internal cache for callers that seal a canonical CSR and share its
// lifetime. The public CachedConjugateGradient remains safe for borrowed
// or mutable caller matrices and keeps its existing layout.
class SharedMatrixCgCache {
public:
    [[nodiscard]] SolverResult solve(
        const std::shared_ptr<const CsrMatrix>& matrix,
        std::span<const double> rhs,
        const SolverOptions& options,
        std::span<const double> initial_guess = {},
        ConjugateGradientTimings* timings = nullptr
    );

    // A memory-constrained caller may deliberately give up an exact
    // factor-cache hit across different assembly keys. Keep build counts.
    void release_cached_factor() noexcept {
        factor_.reset();
        key_.reset();
    }
    [[nodiscard]] bool has_cached_factor() const noexcept { return factor_.has_value(); }
    [[nodiscard]] std::size_t factor_builds() const noexcept { return factor_builds_; }

private:
    std::shared_ptr<const CsrMatrix> key_;
    std::optional<CompactIc0Factor> factor_;
    std::size_t factor_builds_{};
};

} // namespace toxal::linalg::detail
