#pragma once
#include "toxal/linalg/csr_block_response.hpp"
namespace toxal::linalg {
enum class SchurStatus { Enclosed, InteriorUnverified, ArithmeticRange };
enum class SchurSign { Undetermined, NonnegativeVerified, NegativeDirectionVerified };
struct SchurCertificate {
    SchurStatus status{SchurStatus::InteriorUnverified};
    SchurSign sign{SchurSign::Undetermined};
    std::size_t ports{};
    // Row-major symmetric matrices enclosing S=C-B^T A^-1 B in Loewner order.
    std::vector<double> lower,upper;
    // Directional enclosure for optional user probe; valid only if Enclosed.
    double direction_lower{},direction_upper{};
};
// A is interior square CSR; B / X column-major, C row-major exactly symmetric.
// Optional positive port weights for sufficient PSD certificate of lower matrix;
// optional probe is a nonzero vector of ports values. Neither is required.
// Finite represented model only; failure to certify sign is not a negative result.
[[nodiscard]] SchurCertificate certify_csr_schur(
    const CsrMatrix& a,std::size_t ports,std::span<const double> b,
    std::span<const double> c,std::span<const double> x,
    std::span<const double> interior_weights={},std::span<const double> port_weights={},
    std::span<const double> probe={});
}
