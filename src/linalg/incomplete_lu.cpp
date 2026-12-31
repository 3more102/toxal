#include "toxal/linalg/incomplete_lu.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace toxal::linalg {
namespace {
double checked(long double value) {
    if(!std::isfinite(value)||std::abs(value)>static_cast<long double>(std::numeric_limits<double>::max()))
        throw std::overflow_error("ILU(0) coefficient or solve outside finite binary64 range.");
    return static_cast<double>(value);
}
constexpr double pivot_floor=1e-6;
}
IncompleteLu0::IncompleteLu0(const CsrMatrix& matrix,bool safeguard) {
    const auto n=matrix.rows();
    if(n==0||matrix.columns()!=n)throw std::invalid_argument("ILU(0) requires a nonempty square matrix.");
    row_scale_.assign(n,0.);offsets_.resize(n+1);diagonal_.resize(n);
    std::vector<unsigned char> has_diagonal(n,0);
    matrix.for_each_nonzero([&](std::size_t i,std::size_t j,double v){
        if(!std::isfinite(v))throw std::invalid_argument("ILU(0) requires finite coefficients.");
        row_scale_[i]=std::max(row_scale_[i],std::abs(v));
        if(i==j)has_diagonal[i]=1;
        ++offsets_[i+1];
    });
    for(std::size_t i=0;i<n;++i){
        if(!(row_scale_[i]>0))throw std::invalid_argument("ILU(0) requires a nonzero row scale.");
        if(!has_diagonal[i]){
            if(!safeguard)throw std::invalid_argument("Strict ILU(0) requires every diagonal slot.");
            ++offsets_[i+1];
        }
        if(offsets_[i+1]>std::numeric_limits<std::size_t>::max()-offsets_[i])
            throw std::length_error("ILU(0) storage size overflow.");
        offsets_[i+1]+=offsets_[i];
    }
    columns_.resize(offsets_.back());values_.resize(offsets_.back());
    auto cursor=offsets_;
    auto insert_diagonal=[&](std::size_t i){
        const auto at=cursor[i]++;columns_[at]=i;values_[at]=0.;diagonal_[i]=at;
        has_diagonal[i]=1;
    };
    matrix.for_each_nonzero([&](std::size_t i,std::size_t j,double v){
        if(!has_diagonal[i]&&j>i)insert_diagonal(i);
        const auto at=cursor[i]++;columns_[at]=j;values_[at]=v/row_scale_[i];
        if(v!=0 && values_[at]==0)
            throw std::overflow_error("ILU(0) row equilibration lost a nonzero coefficient.");
        if(j==i)diagonal_[i]=at;
    });
    for(std::size_t i=0;i<n;++i)if(!has_diagonal[i])insert_diagonal(i);
    diagnostics_.stored_nonzeros=values_.size();
    diagnostics_.minimum_relative_pivot=std::numeric_limits<double>::infinity();
    for(std::size_t i=0;i<n;++i){
        // Eliminate lower columns in sorted natural order. Merge only
        // existing upper positions of the earlier row into the current
        // pattern; all other potential fill is discarded.
        const double original_diagonal=values_[diagonal_[i]];
        for(auto pos=offsets_[i];pos<diagonal_[i];++pos){
            const auto j=columns_[pos];
            const auto m=checked(static_cast<long double>(values_[pos])/values_[diagonal_[j]]);
            values_[pos]=m;diagnostics_.maximum_multiplier=std::max(diagnostics_.maximum_multiplier,std::abs(m));
            auto r=pos+1;
            auto u=diagonal_[j]+1;
            while(r<offsets_[i+1]&&u<offsets_[j+1]){
                if(columns_[r]<columns_[u])++r;
                else if(columns_[r]>columns_[u])++u;
                else{
                    values_[r]=checked(static_cast<long double>(values_[r])-
                        static_cast<long double>(m)*values_[u]);
                    ++r;++u;
                }
            }
        }
        auto& pivot=values_[diagonal_[i]];
        if(std::abs(pivot)<pivot_floor){
            if(!safeguard)throw std::runtime_error("Strict ILU(0) encountered an unresolved row-scaled pivot.");
            const auto sign=pivot!=0.?pivot:original_diagonal;
            pivot=std::copysign(pivot_floor,sign);++diagnostics_.modified_pivots;
        }
        diagnostics_.minimum_relative_pivot=std::min(diagnostics_.minimum_relative_pivot,std::abs(pivot));
    }
}
void IncompleteLu0::solve_into(std::span<const double> rhs,std::span<double> output) const {
    const auto n=dimension();
    if(rhs.size()!=n||output.size()!=n||
       !std::all_of(rhs.begin(),rhs.end(),[](double v){return std::isfinite(v);}))
        throw std::invalid_argument("ILU(0) requires a finite matching RHS.");
    for(std::size_t i=0;i<n;++i){
        long double z=static_cast<long double>(rhs[i])/row_scale_[i];
        for(auto p=offsets_[i];p<diagonal_[i];++p)
            z-=static_cast<long double>(values_[p])*output[columns_[p]];
        output[i]=checked(z);
    }
    for(std::size_t i=n;i-->0;){
        long double z=output[i];
        for(auto p=diagonal_[i]+1;p<offsets_[i+1];++p)
            z-=static_cast<long double>(values_[p])*output[columns_[p]];
        output[i]=checked(z/values_[diagonal_[i]]);
    }
}
std::vector<double> IncompleteLu0::solve(std::span<const double> rhs) const {
    std::vector<double> result(dimension());solve_into(rhs,result);return result;
}
} // namespace toxal::linalg
