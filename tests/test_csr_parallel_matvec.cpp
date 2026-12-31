#include "test_framework.hpp"
#include "toxal/linalg/csr_matrix.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <future>
#include <limits>
#include <vector>
using namespace toxal::linalg;
namespace {
bool same(std::span<const double> a,std::span<const double> b){
    if(a.size()!=b.size())return false;
    for(std::size_t i=0;i<a.size();++i)
        if(std::bit_cast<std::uint64_t>(a[i])!=std::bit_cast<std::uint64_t>(b[i]))return false;
    return true;
}
std::pair<CsrMatrix,std::vector<double>> extreme_fixture(){
    constexpr std::size_t n=8192;
    const auto max=std::numeric_limits<double>::max();
    const auto tiny=std::numeric_limits<double>::denorm_min();
    std::vector<Triplet> e;
    for(std::size_t i=0;i<n;++i)switch(i%6){
        case 0:e.insert(e.end(),{{i,0,max},{i,1,-max},{i,2,1}});break;
        case 1:e.insert(e.end(),{{i,2,1e16},{i,3,1},{i,4,-1e16}});break;
        case 2:e.push_back({i,5,tiny});break;
        case 3:e.insert(e.end(),{{i,6,1},{i,7,-1}});break;
        case 4:break;
        case 5:e.insert(e.end(),{{i,2,3},{i,4,5}});break;
    }
    return {CsrMatrix::from_triplets(n,8,e),{2,2,1,1,1,1.5,
        std::numeric_limits<double>::infinity(),std::numeric_limits<double>::infinity()}};
}
template<class F>bool rejects(F&& f){try{f();}catch(const std::invalid_argument&){return true;}return false;}
}
TOXAL_TEST(csr_parallel_preserves_exact_rescue_and_nonfinite_rows_bitwise){
    const auto [A,x]=extreme_fixture();const auto reference=A.multiply(x);
    for(std::size_t requested:{1,2,4,8,32}){
        const auto r=A.multiply_parallel(x,requested);
        TOXAL_REQUIRE(same(r.values,reference));
        TOXAL_REQUIRE(r.workers_used()>=1&&r.workers_used()<=requested);
        TOXAL_REQUIRE(r.row_boundaries.front()==0&&r.row_boundaries.back()==A.rows());
        TOXAL_REQUIRE(std::adjacent_find(r.row_boundaries.begin(),r.row_boundaries.end(),std::greater_equal<>())==r.row_boundaries.end());
        if(requested>1)TOXAL_REQUIRE(r.workers_used()>1);
    }
    TOXAL_REQUIRE(reference[0]==1&&reference[1]==1);
    TOXAL_REQUIRE(reference[2]==2*std::numeric_limits<double>::denorm_min());
    TOXAL_REQUIRE(std::isnan(reference[3])&&reference[4]==0&&reference[5]==8);
}
TOXAL_TEST(csr_parallel_balances_skewed_rows_and_supports_concurrent_readers){
    constexpr std::size_t n=8192,d=1024;
    std::vector<Triplet> e;std::vector<std::size_t> weights(n,1);
    for(std::size_t i=0;i<n;++i){
        const std::size_t count=i<128?d:1;weights[i]+=count;
        for(std::size_t j=0;j<count;++j)e.push_back({i,j,1});
    }
    const auto A=CsrMatrix::from_triplets(n,d,e);std::vector<double>x(d,1);
    auto a=std::async(std::launch::async,[&]{return A.multiply_parallel(x,4);});
    auto b=std::async(std::launch::async,[&]{return A.multiply_parallel(x,4);});
    const auto r=a.get(),s=b.get();
    TOXAL_REQUIRE(r.workers_used()==4&&r.row_boundaries==s.row_boundaries);
    TOXAL_REQUIRE(same(r.values,s.values)&&same(r.values,A.multiply(x)));
    std::vector<std::size_t> work;
    for(std::size_t i=1;i<r.row_boundaries.size();++i){
        std::size_t sum=0;for(auto j=r.row_boundaries[i-1];j<r.row_boundaries[i];++j)sum+=weights[j];
        work.push_back(sum);
    }
    TOXAL_REQUIRE(*std::max_element(work.begin(),work.end())-*std::min_element(work.begin(),work.end())<=2*(d+1));
}
TOXAL_TEST(csr_parallel_validates_worker_count_dimensions_and_serial_fallbacks){
    const auto A=CsrMatrix::from_triplets(2,2,{{0,0,1},{1,1,1}});
    const std::array x{1.,2.};
    TOXAL_REQUIRE(rejects([&]{(void)A.multiply_parallel(x,0);}));
    TOXAL_REQUIRE(rejects([&]{(void)A.multiply_parallel(x,33);}));
    TOXAL_REQUIRE(rejects([&]{(void)A.multiply_parallel(std::array{1.},4);}));
    TOXAL_REQUIRE(A.multiply_parallel(x,32).workers_used()==1);
    const auto empty=CsrMatrix::from_triplets(0,2,{});
    const auto r=empty.multiply_parallel(x,8);
    TOXAL_REQUIRE(r.values.empty()&&r.workers_used()==0&&r.row_boundaries==std::vector<std::size_t>{0});
    const auto no_columns=CsrMatrix::from_triplets(8192,0,{});
    const auto zeros=no_columns.multiply_parallel({},4);
    TOXAL_REQUIRE(zeros.values==std::vector<double>(8192,0.)&&zeros.workers_used()==2);
    const auto [large,u]=extreme_fixture();
    struct Restore {int original;~Restore(){if(original!=-1)std::fesetround(original);}} restore{std::fegetround()};
    if(std::fesetround(FE_DOWNWARD)==0){
        const auto q=large.multiply_parallel(u,8);
        TOXAL_REQUIRE(q.workers_used()==1&&same(q.values,large.multiply(u)));
    }
}
