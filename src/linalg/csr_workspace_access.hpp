#pragma once

#include "nova/linalg/csr_matrix.hpp"

namespace nova::linalg::detail {

// The solvers supply nonoverlapping input/output vectors with matrix dimensions.
// Public CSR operations keep their existing validation.
class CsrWorkspaceAccess {
public:
    static void multiply(const CsrMatrix& matrix, std::span<const double> input,
                         std::span<double> output) {
        matrix.multiply_rows_unchecked(0U, input, output);
    }
};

} // namespace nova::linalg::detail
