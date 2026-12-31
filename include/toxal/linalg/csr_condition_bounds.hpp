#pragma once
#include "toxal/linalg/conjugate_gradient.hpp"
#include <optional>
namespace toxal::linalg {
struct CsrConditionOptions {
    std::size_t maximum_probe_rounds{6}; // at most two native CG solves per round
    std::size_t maximum_cg_iterations{1000};
    double probe_relative_tolerance{1e-8};
    bool try_comparison_scaled_witness{true};
};
struct CsrConditionBounds {
    double matrix_norm_one_lower{},matrix_norm_one_upper{};
    double condition_lower{1};
    std::optional<double> condition_upper;
    bool exact_null_witness{};
    bool upper_uses_scaled_witness{};
    std::size_t lower_candidates{},native_probe_solves{},native_probe_converged{};
    std::size_t comparison_solves{},upper_witness_assessments{};
    std::vector<double> lower_witness,upper_witness;
};
// Bounded 1-norm condition diagnostics for finite exactly symmetric CSR with
// positive diagonal (SPD expected for the CG probe, not assumed for bounds).
// Lower bound: ||A||_1 ||x||_1/||A*x||_1 with outward-rounded evaluations;
// exact nonzero null vector is a distinct singularity witness.
// Upper bound only with positive comparison-matrix witness w:
// diag(A)w-|offdiag(A)|w>0, implying ||A^-1||_1 <= max(w)/min(Bw).
// No upper bound if a witness cannot be verified. Inner approximate solves
// generate candidates only and are not themselves evidence of either bound.
// Requires round-to-nearest and IEEE binary64; conservative outward rounding
// on represented inputs, not a physical/continuum certificate.
[[nodiscard]] CsrConditionBounds estimate_symmetric_csr_condition_bounds(
    const CsrMatrix&,const CsrConditionOptions& = {});
}
