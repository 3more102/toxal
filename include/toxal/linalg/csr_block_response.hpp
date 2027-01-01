#pragma once
#include "toxal/linalg/csr_matrix.hpp"
namespace toxal::linalg {
enum class BlockResponseStatus { Certified, CoercivityUnverified, ArithmeticRange };
struct BlockResponseCertificate {
    BlockResponseStatus status{BlockResponseStatus::CoercivityUnverified};
    std::size_t columns{};
    // Usable only if Certified. Symmetric row-major columns x columns.
    // In real arithmetic on represented values, lower <= K <= upper in
    // Loewner order, K=B^T*A^{-1}*B. No componentwise interpretation.
    std::vector<double> lower,upper;
    // Additional matrix G>=R^T*A^{-1}*R (Loewner), R=B-A*X.
    std::vector<double> residual_upper;
    double minimum_diagonal_lower{};
};
// B and arbitrary trial fields X are column-major, n*columns values.
// 1<=columns<=16; weights optional positive comparison vector (ones default).
// Invalid input throws. Failed positive witness or arithmetic range abstains.
// All matrices refer solely to declared, represented finite coefficients.
[[nodiscard]] BlockResponseCertificate certify_csr_block_response(
    const CsrMatrix&,std::size_t columns,std::span<const double> b,
    std::span<const double> x,std::span<const double> weights={});
}
