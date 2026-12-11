#include "toxal/linalg/gmres.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <new>
#include <stdexcept>
#include <vector>
#include <unistd.h>

namespace {
std::size_t minimum_bytes, large_allocations, large_bytes;
bool count_allocations;
}

void* operator new(std::size_t size) {
    if (count_allocations && size >= minimum_bytes) {
        ++large_allocations;
        large_bytes += size;
    }
    if (void* p = std::malloc(size == 0 ? 1 : size)) return p;
    throw std::bad_alloc();
}
void operator delete(void* ptr) noexcept { std::free(ptr); }
void operator delete(void* ptr, std::size_t) noexcept { std::free(ptr); }

int main(int argc, char** argv) {
    using namespace toxal::linalg;
    const auto require = [](bool condition, const char* reason) {
        if (!condition) throw std::runtime_error(reason);
    };
    try {
        require(argc == 5, "Usage: verify_gmres_workspace SIDE REPEATS TRACE RESTART");
        const auto converted_side = std::stoull(argv[1]);
        const auto repeats = std::stoull(argv[2]);
        const auto restart = std::stoull(argv[4]);
        require(converted_side >= 16 && converted_side <= 384 &&
                repeats >= 1 && repeats <= 500 && restart >= 2 && restart <= 256, "Unsupported witness size");
        const auto side = static_cast<std::size_t>(converted_side);
        const std::size_t n = side * side;
        std::vector<Triplet> entries;
        entries.reserve(5*n);
        std::vector<double> exact(n), guess(n), rhs(n);
        for (std::size_t i = 0; i < n; ++i) {
            exact[i] = static_cast<double>((37*i + 11*(i/side)) % 1021) / 512.0 - 1.0;
            guess[i] = 0.25;
        }
        // Hand-coded 5-point stencil is also the independent residual oracle.
        const auto stencil = [=](auto i, const auto& x) {
            double result = (4.125 + 0.125*static_cast<double>(i%9))*x[i];
            if (i >= side) result -= 0.75*x[i-side];
            if (i%side != 0) result -= x[i-1];
            if (i%side+1 < side) result -= 0.5*x[i+1];
            if (i+side < n) result -= 1.125*x[i+side];
            return result;
        };
        for (std::size_t i = 0; i < n; ++i) {
            entries.push_back({i,i,4.125 + 0.125*static_cast<double>(i%9)});
            if (i >= side) entries.push_back({i,i-side,-0.75});
            if (i%side != 0) entries.push_back({i,i-1,-1});
            if (i%side+1 < side) entries.push_back({i,i+1,-0.5});
            if (i+side < n) entries.push_back({i,i+side,-1.125});
            rhs[i] = stencil(i,exact);
        }
        const auto matrix = CsrMatrix::from_triplets(n,n,entries);
        std::vector<Triplet>().swap(entries);
        std::ofstream trace(argv[3],std::ios::binary);
        require(static_cast<bool>(trace), "Cannot open trace");
        const auto bits = [&](std::uint64_t x) {
            for (unsigned b=0; b<8; ++b) trace.put(static_cast<char>((x >> (b*8)) & 0xffU));
        };
        const auto real = [&](double v) { bits(std::bit_cast<std::uint64_t>(v)); };
        const auto record = [&](const SolverResult& r) {
            bits(r.iterations); bits(r.converged);
            real(r.initial_residual_norm); real(r.residual_norm);
            bits(r.message.size()); trace << r.message;
            for (double x : r.solution) real(x);
        };
        const auto current_rss = [&] {
            std::ifstream statm("/proc/self/statm");
            std::uint64_t pages = 0, resident = 0;
            require(static_cast<bool>(statm >> pages >> resident), "Cannot read process resident memory");
            const auto page_size = sysconf(_SC_PAGESIZE);
            require(page_size > 0, "Cannot determine Linux page size");
            return resident * static_cast<std::uint64_t>(page_size) / 1024U;
        };
        const auto same_result = [](const auto& a, const auto& b) {
            const auto same_bits = [](double x, double y) {
                return std::bit_cast<std::uint64_t>(x) == std::bit_cast<std::uint64_t>(y);
            };
            return a.iterations==b.iterations && a.converged==b.converged &&
                   same_bits(a.residual_norm,b.residual_norm) &&
                   same_bits(a.initial_residual_norm,b.initial_residual_norm) &&
                   a.message==b.message && a.solution.size()==b.solution.size() &&
                   std::equal(a.solution.begin(),a.solution.end(),b.solution.begin(),same_bits);
        };
        minimum_bytes = n*sizeof(double);
        std::cout << "mode,unknowns,repetitions,success_iterations,large_allocations,large_bytes,"
                     "max_solution_error,independent_residual,seconds,rss_first_kib,rss_max_kib,rss_last_kib\n";
        for (const auto type : {PreconditionerType::None, PreconditionerType::Jacobi}) {
            large_allocations=large_bytes=0;
            std::size_t iterations=0;
            double max_error=0, max_residual=0;
            double seconds=0;
            const GmresOptions options{{500,1e-11,1e-14,type},static_cast<std::size_t>(restart)};
            const auto solve = [&](auto&& initial, auto opts, bool measured) {
                const auto start=std::chrono::steady_clock::now();
                count_allocations=measured;
                auto r=solve_gmres(matrix,rhs,opts,initial);
                count_allocations=false;
                if (measured) {
                    seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
                }
                return r;
            };
            // Warm up each mode before sampling.
            require(solve(guess,options,false).converged,"Warmup failed");
            const auto exact_guess=solve(exact,options,false);
            require(exact_guess.converged && exact_guess.iterations==0,"Exact guess did not converge initially");
            record(exact_guess);
            auto cap=options;
            cap.solver.max_iterations=13;
            SolverResult first, first_limited;
            std::uint64_t rss_first=0, rss_max=0, rss_last=0;
            for (std::size_t k=0; k<repeats; ++k) {
                const auto r=solve(guess,options,true);
                require(r.converged && r.iterations>1,"GMRES did not converge as expected");
                iterations+=r.iterations;
                double squared=0;
                for (std::size_t i=0; i<n; ++i) {
                    max_error=std::max(max_error,std::abs(r.solution[i]-exact[i]));
                    const auto rr=rhs[i]-stencil(i,r.solution);
                    squared+=rr*rr;
                }
                max_residual=std::max(max_residual,std::sqrt(squared));
                require(max_error<1e-8 &&
                        max_residual<=1.01*options.solver.relative_tolerance*r.initial_residual_norm,
                        "Independent stencil check rejected a converged solve");
                const auto limited=solve(guess,cap,false);
                require(!limited.converged && limited.iterations==13 &&
                        limited.message=="GMRES reached the maximum Arnoldi iteration count before convergence.",
                        "Iteration-cap control failed");
                if (k==0) {
                    record(r); record(limited);
                    first=r; first_limited=limited;
                } else {
                    require(same_result(r,first) && same_result(limited,first_limited),
                            "Repeated solve or cap control drifted");
                }
                if (k==0 || (k+1)%25==0 || k+1==repeats) {
                    rss_last=current_rss();
                    if (k==0) rss_first=rss_last;
                    rss_max=std::max(rss_max,rss_last);
                }
            }
            std::cout <<static_cast<int>(type)<<','<<n<<','<<repeats<<','<<iterations<<','
                      <<large_allocations<<','<<large_bytes<<','<<std::setprecision(17)
                      <<max_error<<','<<max_residual<<','<<seconds<<','<<rss_first
                      <<','<<rss_max<<','<<rss_last<<'\n';
        }
        trace.close();
        require(static_cast<bool>(trace),"Trace close failed");
    } catch (const std::exception& error) {
        count_allocations=false;
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
