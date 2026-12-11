#pragma once

#include "ic0_factor_kernel.hpp"
#include "ic0_apply_dispatch.hpp"

namespace toxal::linalg::detail {

// Internal immutable-factor representation. The row count bounds column
// indices; the exact symmetric lower sparsity bounds all row offsets.
// If either bound exceeds u32, build the full native-width arrays instead.
class CompactIc0Factor {
public:
    explicit CompactIc0Factor(const CsrMatrix& matrix, bool allow_cpu_dispatch = true)
        : kernels_(choose_ic0_apply_kernels(allow_cpu_dispatch)) {
        const auto rows=matrix.rows(), nnz=matrix.non_zeros();
        compact_=sizeof(std::size_t)>sizeof(std::uint32_t) && nnz>=rows &&
                 ic0_u32_fits(rows,(nnz-rows)/2U);
        if (compact_) build_ic0_factor(matrix, offsets32_, columns32_, lower_, diagonal_);
        else build_ic0_factor(matrix, offsets_native_, columns_native_, lower_, diagonal_);
    }

    [[nodiscard]] std::size_t dimension() const noexcept { return diagonal_.size(); }
    [[nodiscard]] bool uses_u32() const noexcept { return compact_; }
    [[nodiscard]] bool uses_x86_fma() const noexcept { return kernels_.uses_x86_fma; }

    void apply_into(std::span<const double> rhs, std::span<double> out) const {
        validate_ic0_rhs(dimension(),rhs);
        if (out.size()!=rhs.size()) throw std::invalid_argument("IC(0) result dimension mismatch.");
        // Source and destination are separate in CG. An exactly in-place solve
        // is also safe: forward substitution consumes rhs[i] before writing it.
        if (compact_) kernels_.compact(offsets32_,columns32_,lower_,diagonal_,rhs,out);
        else kernels_.native(offsets_native_,columns_native_,lower_,diagonal_,rhs,out);
    }

private:
    Ic0ApplyKernels kernels_;
    std::vector<std::uint32_t> offsets32_, columns32_;
    std::vector<std::size_t> offsets_native_, columns_native_;
    std::vector<double> lower_, diagonal_;
    bool compact_{};
};

} // namespace toxal::linalg::detail
