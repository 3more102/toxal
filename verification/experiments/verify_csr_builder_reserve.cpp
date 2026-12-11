#include "streaming_csr_builder.hpp"

#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <new>
#include <stdexcept>
#include <sys/resource.h>

namespace {
std::size_t minimum_bytes, requests, requested_bytes;
bool count_requests;
}

void* operator new(std::size_t size) {
    if (count_requests && size>=minimum_bytes) { ++requests; requested_bytes+=size; }
    if (auto* p=std::malloc(size==0 ? 1 : size)) return p;
    throw std::bad_alloc();
}
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }

int main() {
    using namespace toxal::linalg;
    try {
        constexpr std::size_t n=1310720;
        constexpr double tolerance=0.25;
        const auto width=[](std::size_t row) {return row%32==0 ? 31U : 16U;};
        const auto initial=[](std::size_t d) {return 0.25+0.125*(d%5);};
        detail::StreamingCsrBuilder builder(n,n,true);
        std::size_t expected_count=0;
        for (std::size_t row=0;row<n;++row) {
            for (std::size_t d=width(row);d-- > 0;) {
                const auto col=(row+d)%n;
                builder.add(row,col,initial(d));
                if (d%7==0) builder.add(row,col,-initial(d));
                else if (initial(d)>tolerance) ++expected_count;
            }
        }
        rusage before{}, after{};
        if (getrusage(RUSAGE_SELF,&before)!=0) throw std::runtime_error("Cannot measure fixture RSS");
        minimum_bytes=n*sizeof(double);
        const auto start=std::chrono::steady_clock::now();
        count_requests=true;
        const CsrMatrix result=std::move(builder).finish(tolerance);
        count_requests=false;
        const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        if (getrusage(RUSAGE_SELF,&after)!=0) throw std::runtime_error("Cannot measure result RSS");
        std::uint64_t fingerprint=14695981039346656037ULL;
        std::size_t visited=0, previous_row=0, previous_col=0;
        result.for_each_nonzero([&](std::size_t row,std::size_t col,double value) {
            const auto d=(col+n-row)%n;
            if (d>=width(row) || d%7==0 || value!=initial(d) || !(value>tolerance) ||
                (visited!=0 && (row<previous_row || (row==previous_row && col<=previous_col)))) {
                throw std::runtime_error("Independent canonical stencil check disagrees");
            }
            for (std::uint64_t word:{static_cast<std::uint64_t>(row),
                                     static_cast<std::uint64_t>(col),
                                     std::bit_cast<std::uint64_t>(value)}) {
                fingerprint^=word;
                fingerprint*=1099511628211ULL;
            }
            previous_row=row;
            previous_col=col;
            ++visited;
        });
        if (expected_count!=visited || result.non_zeros()!=visited) {
            throw std::runtime_error("Unexpected number of retained entries");
        }
        std::cout<<"rows,nonzeros,fingerprint,large_allocations,large_bytes,fixture_peak_rss_kib,final_peak_rss_kib,finish_seconds\n"
                 <<n<<','<<visited<<','<<std::hex<<fingerprint<<std::dec<<','<<requests
                 <<','<<requested_bytes<<','<<before.ru_maxrss<<','<<after.ru_maxrss<<','<<elapsed<<'\n';
    } catch (const std::exception& e) {
        count_requests=false;
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
