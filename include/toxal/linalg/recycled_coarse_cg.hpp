#pragma once
#include "toxal/linalg/conjugate_gradient.hpp"
#include <memory>
namespace toxal::linalg {
struct RecycledCoarseCgOptions {
    std::size_t maximum_dimension{32}; // 1..64
    double relative_independence_tolerance{1e-10};
    PreconditionerType base_preconditioner{PreconditionerType::Jacobi};
};
struct RecycledCoarseAugmentResult {
    std::size_t accepted{},dependent{},capacity_rejected{},dimension{},coarse_builds{};
};
struct RecycledCoarseCgResult {
    SolverResult solver;
    ConjugateGradientTimings timings;
    double independently_recomputed_residual_norm{},original_residual_limit{};
    bool residual_validated{};
    std::size_t coarse_dimension{},coarse_builds{},base_factor_builds{},stored_coarse_doubles{};
};
// Fixed SPD balanced coarse correction Q+(I-QA) B^-1 (I-AQ),
// Q=Z(Z^T A Z)^-1 Z^T. Uses actual original-A native PCG, not a singular
// deflated linear system. Owns an immutable matrix copy and fixed base
// inverse. Basis may be augmented between solves only (not thread-safe).
// Caller supplies SPD A; exact symmetry/positive diagonal are validated,
// not a complete SPD proof. Coarse Cholesky must succeed.
class RecycledCoarseCg {
public:
    explicit RecycledCoarseCg(const CsrMatrix&,const RecycledCoarseCgOptions& = {});
    ~RecycledCoarseCg();
    RecycledCoarseCg(RecycledCoarseCg&&) noexcept;
    RecycledCoarseCg& operator=(RecycledCoarseCg&&) noexcept;
    RecycledCoarseCg(const RecycledCoarseCg&)=delete;
    RecycledCoarseCg& operator=(const RecycledCoarseCg&)=delete;
    // Two-pass Euclidean rank filtering, then staged AZ/coarse Cholesky.
    // Invalid vectors or failed coarse build leave the previous state.
    // Input vectors may be completed solve snapshots or declared modes.
    [[nodiscard]] RecycledCoarseAugmentResult augment(std::span<const std::vector<double>>);
    [[nodiscard]] std::vector<double> apply_inverse(std::span<const double>) const;
    // SolverOptions.preconditioner must be None: this object owns the action.
    [[nodiscard]] RecycledCoarseCgResult solve(std::span<const double>,
        const SolverOptions& = {},std::span<const double> initial_guess = {});
private:
    struct Impl;std::unique_ptr<Impl> impl_;
};
}
