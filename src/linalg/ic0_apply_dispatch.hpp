#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace toxal::linalg::detail {

template<class Index>
using Ic0ApplyFunction = void (*)(const std::vector<Index>&,
                                  const std::vector<Index>&,
                                  const std::vector<double>&,
                                  const std::vector<double>&,
                                  std::span<const double>,
                                  std::span<double>);

struct Ic0ApplyKernels {
    Ic0ApplyFunction<std::uint32_t> compact;
    Ic0ApplyFunction<std::size_t> native;
    bool uses_x86_fma{};
};

// Resolve once per immutable factor. The portable path can always be
// selected, even on a capable host, for equivalence checks.
[[nodiscard]] Ic0ApplyKernels choose_ic0_apply_kernels(bool allow_cpu_dispatch = true) noexcept;

} // namespace toxal::linalg::detail
