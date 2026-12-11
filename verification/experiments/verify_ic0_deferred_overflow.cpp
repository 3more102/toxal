// Verification-only experiment. Do not change the production dispatch here.
#include "../../src/linalg/ic0_apply_dispatch.hpp"
#include "../../src/linalg/ic0_factor_kernel.hpp"

#include <array>
#include <chrono>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <string_view>

#if defined(__linux__)
#include <sys/resource.h>
#endif

namespace {
using Index=std::uint32_t;
using namespace toxal::linalg::detail;
using Indices=std::vector<Index>;
using Values=std::vector<double>;
void check(bool valid,const char* message) {
    if (!valid) throw std::runtime_error(message);
}
struct Factor { Indices offsets, columns; Values lower, diagonal; };

#if defined(__GNUC__) && !defined(__clang__) && defined(__linux__) && defined(__x86_64__)
[[gnu::always_inline]]
#endif
inline void deferred(const Indices& row_offsets,const Indices& columns,
                     const Values& lower,const Values& diagonal,
                     std::span<const double> rhs,std::span<double> result) {
    for (std::size_t i=0;i<diagonal.size();++i) {
        double value=rhs[i];
        for (auto j=row_offsets[i];j<row_offsets[i+1];++j)
            value=std::fma(-lower[j],result[columns[j]],value);
        result[i]=value/diagonal[i];
        if (!std::isfinite(result[i])) throw std::overflow_error("IC(0) forward solve overflow.");
    }
    for (std::size_t i=diagonal.size();i-- >0;) {
        // A scatter destination is always strictly earlier. Infinity or NaN
        // cannot become finite under FMA with the other two operands finite.
        // Check that accumulated value before it could feed another row.
        if (!std::isfinite(result[i])) throw std::overflow_error("IC(0) backward update overflow.");
        const double solved=result[i]/diagonal[i];
        result[i]=solved;
        if (!std::isfinite(solved)) throw std::overflow_error("IC(0) backward solve overflow.");
        for (auto j=row_offsets[i];j<row_offsets[i+1];++j) {
            auto& value=result[columns[j]];
            value=std::fma(-lower[j],solved,value);
        }
    }
}

#if defined(__GNUC__) && !defined(__clang__) && defined(__linux__) && defined(__x86_64__)
[[gnu::target("avx,fma"),gnu::optimize("fp-contract=off"),gnu::noinline]]
void deferred_fma(const Indices& offsets,const Indices& columns,
                 const Values& lower,const Values& diagonal,
                 std::span<const double> rhs,std::span<double> result) {
    deferred(offsets,columns,lower,diagonal,rhs,result);
}
#endif

void apply(auto kernel,const Factor& factor,std::span<const double> rhs,std::span<double> result) {
    kernel(factor.offsets,factor.columns,factor.lower,factor.diagonal,rhs,result);
}
void add_row(Factor& f,std::size_t row,std::span<const std::size_t> offsets) {
    for (const auto k:offsets) if (row>=k) {
        f.columns.push_back(static_cast<Index>(row-k));
        f.lower.push_back((k%2==0 ? -.03125 : .015625)*static_cast<double>(1+row%7));
    }
    f.offsets.push_back(static_cast<Index>(f.columns.size()));
}
Factor representative(unsigned axis) {
    const std::size_t n=axis, m=n*n;
    const std::size_t count=m*n;
    const std::array<std::size_t,7> patterns{m+n+1,m+n,m+1,m,n+1,n,1};
    static_assert(std::numeric_limits<Index>::digits==32);
    check(ic0_u32_fits(count,count*patterns.size()),"factor exceeds compact indexing");
    Factor f{{0},{},{},Values(count)};
    f.columns.reserve(count*patterns.size());
    f.lower.reserve(count*patterns.size());
    f.offsets.reserve(count+1);
    for (std::size_t i=0;i<count;++i) {
        add_row(f,i,patterns);
        f.diagonal[i]=1.25+static_cast<double>(i%21)/128.;
    }
    return f;
}

bool same(std::span<const double> a,std::span<const double> b) {
    return a.size()==b.size() && std::memcmp(a.data(),b.data(),a.size_bytes())==0;
}

void compare_one(const Factor& f,const Values& rhs,auto baseline,auto candidate) {
    Values a(rhs.size()),b(rhs.size());
    apply(baseline,f,rhs,a);
    apply(candidate,f,rhs,b);
    check(same(a,b),"disjoint results differ in bits");
    b=rhs;
    apply(candidate,f,b,b);
    check(same(a,b),"aliased results differ in bits");
}

void negative(const Factor& f,const Values& rhs,auto baseline,auto candidate,
              std::string_view reason) {
    for (auto kernel:{baseline,candidate}) {
        Values out(rhs.size());
        try { apply(kernel,f,rhs,out); }
        catch (const std::overflow_error& e) {check(e.what()==reason,"wrong overflow class");continue;}
        throw std::runtime_error("missing overflow rejection");
    }
}

void suite(auto baseline,auto candidate) {
    const Factor pinning{{0,0,1},{0},{.5},{1.,1.}};
    for (double sign:{1.,-1.}) for (double scale:{0.,1e-300,1e-10,1.,1e100,1e250}) {
        compare_one(pinning,{sign*scale,-sign*scale},baseline,candidate);
    }
    constexpr double huge=std::numeric_limits<double>::max();
    negative(Factor{{0,0},{},{},{1e-300}}, {huge},baseline,candidate,"IC(0) forward solve overflow.");
    negative(Factor{{0,0},{},{},{1e-160}}, {1.},baseline,candidate,"IC(0) backward solve overflow.");
    // The earlier row remains unsolved during the overflowing update.
    negative(Factor{{0,0,1},{0},{-huge},{1.,1.}}, {0.,2.},baseline,candidate,"IC(0) backward update overflow.");
    // A subsequent scatter into that same earlier row cannot restore finiteness.
    negative(Factor{{0,0,1,2},{0,0},{huge,-huge},{1.,1.,1.}}, {0.,2.,2.},
             baseline,candidate,"IC(0) backward update overflow.");
}

void benchmark(unsigned axis,unsigned pairs,unsigned repeats,auto baseline,auto candidate,bool fma) {
    const auto f=representative(axis);
    Values rhs(f.diagonal.size());
    for (std::size_t i=0;i<rhs.size();++i) rhs[i]=static_cast<double>(static_cast<int>(i%113)-56)/32.;
    Values a(rhs.size()),b(rhs.size());
    apply(baseline,f,rhs,a); apply(candidate,f,rhs,b);
    check(same(a,b),"warm-up result is not exact");
    const auto timed=[&](auto kernel,Values& dst) {
        const auto start=std::chrono::steady_clock::now();
        for (unsigned i=0;i<repeats;++i) apply(kernel,f,rhs,dst);
        return std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count()/repeats;
    };
    for (unsigned p=0;p<pairs;++p) {
        double x{},y{};
        if (p%2==0) {x=timed(baseline,a);y=timed(candidate,b);}
        else {y=timed(candidate,b);x=timed(baseline,a);}
        check(same(a,b),"timed output is not exact");
        std::cout<<axis<<','<<rhs.size()<<','<<f.lower.size()<<','<<p<<','<<repeats<<','<<fma<<','
                 <<x<<','<<y;
#if defined(__linux__)
        rusage u{};
        check(getrusage(RUSAGE_SELF,&u)==0,"missing RSS");
        std::cout<<','<<u.ru_maxrss;
#endif
        std::cout<<'\n';
    }
}
}

int main(int argc,char** argv) {
    try {
        const bool measured=argc==2 && std::string_view(argv[1])=="profile";
        check(argc==1 || measured,"usage: WITNESS [profile]");
        const auto portable=choose_ic0_apply_kernels(false);
        suite(portable.compact,&deferred);
        const auto native=choose_ic0_apply_kernels(true);
        auto candidate=&deferred;
#if defined(__GNUC__) && !defined(__clang__) && defined(__linux__) && defined(__x86_64__)
        if (native.uses_x86_fma) candidate=&deferred_fma;
#endif
        suite(native.compact,candidate);
        std::cout<<std::setprecision(12);
        if (measured) {
            benchmark(40,8,32,native.compact,candidate,native.uses_x86_fma);
            benchmark(64,8,16,native.compact,candidate,native.uses_x86_fma);
            benchmark(96,8,8,native.compact,candidate,native.uses_x86_fma);
            benchmark(120,8,6,native.compact,candidate,native.uses_x86_fma);
        } else {
            benchmark(8,2,2,native.compact,candidate,native.uses_x86_fma);
        }
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
