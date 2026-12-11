// Standalone host-memory benchmark; full validation is in the CG unit tests.
#include "../../src/linalg/krylov_norm.hpp"

#include <bit>
#include <chrono>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using Fn = std::optional<double> (*)(std::span<const double>);
std::optional<double> prior(std::span<const double> input) {
    if (!std::all_of(input.begin(), input.end(), [](double x) {return std::isfinite(x);}))
        return std::nullopt;
    return toxal::linalg::detail::euclidean_norm(input);
}
double sample(Fn volatile& operation,std::vector<double>& input,
              unsigned repeats,std::uint64_t expected) {
    const auto start=std::chrono::steady_clock::now();
    for (unsigned j=0;j<repeats;++j) {
        // A sign change leaves the norm invariant and rules out hoisting.
        const auto index=static_cast<std::size_t>(j)*127 % input.size();
        input[index]=-input[index];
        const auto measured=operation(input);
        if (!measured || std::bit_cast<std::uint64_t>(*measured)!=expected)
            throw std::runtime_error("finite residual norm differs in bits");
    }
    return std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start)
        .count()/repeats;
}
}

int main() {
    std::cout<<std::setprecision(12);
    for (const std::size_t count:{115248U,538112U,3451008U}) {
        std::vector<double> input(count);
        for (std::size_t i=0;i<count;++i)
            input[i]=std::ldexp(static_cast<double>((i%93)+1),-4-static_cast<int>(i%32));
        const auto expected=std::bit_cast<std::uint64_t>(*prior(input));
        Fn volatile separate=prior;
        Fn volatile combined=toxal::linalg::detail::finite_euclidean_norm;
        (void)sample(separate,input,2,expected);
        (void)sample(combined,input,2,expected);
        for (unsigned pair=0;pair<8;++pair) {
            constexpr unsigned repeats=16;
            double old_ms{},new_ms{};
            if (pair%2==0) {
                old_ms=sample(separate,input,repeats,expected);
                new_ms=sample(combined,input,repeats,expected);
            } else {
                new_ms=sample(combined,input,repeats,expected);
                old_ms=sample(separate,input,repeats,expected);
            }
            std::cout<<count<<','<<pair<<','<<repeats<<','<<old_ms<<','<<new_ms<<'\n';
        }
    }
}
