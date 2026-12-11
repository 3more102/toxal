// Compare the same public-facing compact-factor entry point in two source trees.
// Build both with the same flags; time only repeated application (not setup or checks).
#include "compact_ic0_factor.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#if defined(__linux__)
#include <sys/resource.h>
#endif

namespace {
struct Cube {
    int side;
    std::size_t n() const { return static_cast<std::size_t>(side)*side*side; }

    // x-, y-, and z- edges. No pair of predecessors of row i is adjacent.
    template<class F> void predecessors(std::size_t i,F visit) const {
        const auto s=static_cast<std::size_t>(side);
        if(i>=s*s) visit(i-s*s,1.0);
        if((i/s)%s) visit(i-s,.75);
        if(i%s) visit(i-1,.5);
    }

    toxal::linalg::CsrMatrix matrix() const {
        std::vector<toxal::linalg::Triplet> t;
        t.reserve(7*n());
        for(std::size_t i=0;i<n();++i) {
            t.push_back({i,i,6.25});
            predecessors(i,[&](std::size_t j,double w) {
                t.push_back({i,j,-w}); t.push_back({j,i,-w});
            });
        }
        return toxal::linalg::CsrMatrix::from_triplets(n(),n(),t);
    }

    // Independent residual of (L L^T)x=b. On this graph the intersection sum
    // for each stored lower entry vanishes. Derive L directly from the stencil,
    // without using the library's factors, equilibration or solve routines.
    double check(const std::vector<double>& b,const std::vector<double>& x) const {
        std::vector<double> d(n()), u(n());
        for(std::size_t i=0;i<n();++i) {
            double pivot=6.25;
            predecessors(i,[&](std::size_t j,double w){ pivot-=std::pow(w/d[j],2); });
            d[i]=std::sqrt(pivot);
            u[i]=d[i]*x[i];
            predecessors(i,[&](std::size_t j,double w){u[j]-=(w/d[j])*x[i];});
        }
        double err=0;
        for(std::size_t i=0;i<n();++i) {
            double value=d[i]*u[i];
            predecessors(i,[&](std::size_t j,double w){value-=(w/d[j])*u[j];});
            if (!std::isfinite(value)) throw std::runtime_error("nonfinite LLt*x");
            err=std::max(err,std::abs(value-b[i]));
        }
        return err;
    }
};
}

int main(int argc,char**argv) {
    if(argc!=3) {std::cerr<<"usage: ic0-bench CUBE_SIDE(2..80) REPETITIONS(1..100)\n"; return 2;}
    const Cube grid{std::stoi(argv[1])};
    const int repeats=std::stoi(argv[2]);
    if(grid.side<2 || grid.side>80 || repeats<1 || repeats>100) return 2;
    const toxal::linalg::detail::CompactIc0Factor factor(grid.matrix());
    std::vector<double> rhs(grid.n()), x(grid.n());
    for(std::size_t i=0;i<rhs.size();++i) rhs[i]=(static_cast<int>((i*97)%251)-125)/128.;
    factor.apply_into(rhs,x);
    const auto start=std::chrono::steady_clock::now();
    for(int i=0;i<repeats;++i) factor.apply_into(rhs,x);
    const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    const double residual=grid.check(rhs,x);
    std::uint64_t digest=14695981039346656037ULL;
    for(double value:x) { digest^=std::bit_cast<std::uint64_t>(value); digest*=1099511628211ULL; }
    std::cout<<std::setprecision(17)<<"{\"n\":"<<grid.n()<<",\"repeats\":"<<repeats
             <<",\"apply_seconds\":"<<seconds<<",\"max_abs_LLt_residual\":"<<residual
             <<",\"digest\":\""<<std::hex<<digest<<std::dec<<"\",\"fma\":"
             <<factor.uses_x86_fma()<<",\"compact\":"<<factor.uses_u32();
#if defined(__linux__)
    rusage stats{};
    if(getrusage(RUSAGE_SELF,&stats)==0) std::cout<<",\"peak_rss_kib\":"<<stats.ru_maxrss;
#endif
    std::cout<<"}\n";
    return residual<2e-13 ? 0:1;
}
