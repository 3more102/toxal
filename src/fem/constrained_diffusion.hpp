#pragma once

#include "toxal/linalg/csr_matrix.hpp"
#include "toxal/linalg/solver_types.hpp"

#include <optional>

namespace toxal::fem::detail {

// Consumes the assembled triplets and RHS. Prescribed identity rows receive
// their exact values in the initial guess, including zero-valued gauge pins.
[[nodiscard]] linalg::SolverResult solve_constrained_diffusion(
    std::vector<linalg::Triplet> entries, std::vector<double> rhs,
    const std::vector<std::optional<double>>& prescribed, const linalg::SolverOptions& options
);

// Compact free-DOF variant. Returns the same full indexed solution and
// residual semantics; prescribed rows are solved exactly by lifting.
[[nodiscard]] linalg::SolverResult solve_constrained_diffusion_reduced(
    std::vector<linalg::Triplet> entries, std::vector<double> rhs,
    const std::vector<std::optional<double>>& prescribed,const linalg::SolverOptions& options
);

} // namespace toxal::fem::detail
