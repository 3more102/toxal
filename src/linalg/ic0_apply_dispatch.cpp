#include "ic0_apply_dispatch.hpp"
#include "ic0_factor_kernel.hpp"

namespace toxal::linalg::detail {
namespace {

#if defined(__linux__) && defined(__x86_64__) && defined(__GNUC__) && \
    !defined(__clang__) && !defined(TOXAL_DISABLE_X86_FMA_IC0)
#define TOXAL_LOCAL_X86_FMA_IC0 1
template<class Index>
[[gnu::target("avx,fma"), gnu::optimize("fp-contract=off"), gnu::noinline]]
void apply_x86_fma(const std::vector<Index>& offsets, const std::vector<Index>& columns,
                   const std::vector<double>& lower, const std::vector<double>& diagonal,
                   std::span<const double> rhs, std::span<double> result) {
    // Same explicit std::fma calls, division order and overflow checks as
    // the portable kernel. Do not enable implicit fused contractions.
    apply_ic0_factor(offsets, columns, lower, diagonal, rhs, result);
}
#endif

} // namespace

Ic0ApplyKernels choose_ic0_apply_kernels(bool allow_cpu_dispatch) noexcept {
#ifdef TOXAL_LOCAL_X86_FMA_IC0
    // GCC's x86 feature initialization accounts for OS AVX state support.
    // No enhanced instruction is reachable through the selector itself.
    if (allow_cpu_dispatch &&
        __builtin_cpu_supports("avx") && __builtin_cpu_supports("fma")) {
        return {&apply_x86_fma<std::uint32_t>, &apply_x86_fma<std::size_t>, true};
    }
#else
    (void)allow_cpu_dispatch;
#endif
    return {&apply_ic0_factor<std::uint32_t>, &apply_ic0_factor<std::size_t>, false};
}

} // namespace toxal::linalg::detail
