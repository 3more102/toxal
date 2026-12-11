#include "../../src/linalg/streaming_csr_builder.hpp"
#include "../../src/linalg/streaming_csr_combination.hpp"

#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <new>
#include <string_view>

namespace {
std::size_t threshold, count, bytes;
bool scoped;
}

void* operator new(std::size_t size) {
    if (scoped && size >= threshold) { ++count; bytes+=size; }
    if (auto* p=std::malloc(size==0 ? 1 : size)) return p;
    throw std::bad_alloc();
}
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }

int main(int argc, char** argv) {
    using namespace toxal::linalg;
    try {
        if (argc!=3) throw std::runtime_error("Usage: verify_streamed_rhs_allocations full|stream TRACE");
        const std::string_view mode=argv[1];
        if (mode!="full" && mode!="stream") throw std::runtime_error("Invalid product mode");
        constexpr std::size_t n=786432;
        constexpr double s=-0.125;
        const auto build=[](bool stiffness) {
            detail::StreamingCsrBuilder builder(n,n);
            for (std::size_t row=0; row<n; ++row) {
                const auto add=[&](std::size_t offset,double coefficient) {
                    builder.add(row,(row+offset)%n,coefficient);
                };
                if (stiffness) {
                    for (auto offset : {0U,1U,2U,3U,4U,5U,6U}) add(offset,0.25+offset*0.25);
                } else {
                    for (auto offset : {0U,1U,2U,7U,8U,9U,10U}) add(offset,0.75+offset*0.125);
                }
            }
            return std::move(builder).finish();
        };
        const auto a=build(false), b=build(true);
        std::vector<double> field(n);
        const auto value=[](std::size_t i) { return static_cast<double>((i*13)%127)/16.0-3.0; };
        for (std::size_t i=0;i<n;++i) field[i]=value(i);
        threshold=n*sizeof(double);
        const auto start=std::chrono::steady_clock::now();
        scoped=true;
        std::vector<double> result;
        if (mode=="stream") {
            detail::validate_streamed_csr_combination(a,1.0,b,s);
            result=detail::multiply_streamed_csr_combination(a,1.0,b,s,field);
        } else {
            result=CsrMatrix::linear_combination(a,1.0,b,s).multiply(field);
        }
        scoped=false;
        const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::ofstream trace(argv[2],std::ios::binary);
        if (!trace) throw std::runtime_error("Cannot open trace");
        for (std::size_t row=0; row<n; ++row) {
            // These dyadic coefficients and values yield an exactly
            // representable independent result even in a different order.
            double expected=0;
            for (auto k : {0U,1U,2U,7U,8U,9U,10U}) expected+=(0.75+k*0.125)*value((row+k)%n);
            for (auto k : {0U,1U,2U,3U,4U,5U,6U}) expected+=s*(0.25+k*0.25)*value((row+k)%n);
            if (expected!=result[row]) throw std::runtime_error("Independent oracle disagrees");
            const auto bits=std::bit_cast<std::uint64_t>(result[row]);
            for (unsigned i=0;i<8;++i) trace.put(static_cast<char>((bits>>(8U*i))&0xffU));
        }
        trace.close();
        if (!trace) throw std::runtime_error("Trace close failed");
        if (mode=="stream" && (count!=1 || bytes!=threshold)) {
            throw std::runtime_error("Streamed path allocated another mesh-scale array");
        }
        const std::size_t full_bytes=threshold+sizeof(std::size_t)*(n+1)+
            n*11*(sizeof(std::size_t)+sizeof(double));
        if (mode=="full" && (count!=4 || bytes!=full_bytes)) {
            throw std::runtime_error("Unexpected full sparse allocation accounting");
        }
        std::cout <<mode<<','<<n<<','<<count<<','<<bytes<<','<<seconds<<'\n';
    } catch (const std::exception& error) {
        scoped=false;
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
