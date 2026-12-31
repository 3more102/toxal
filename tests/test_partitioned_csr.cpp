#include "test_framework.hpp"
#include "toxal/linalg/partitioned_csr.hpp"
#include <bit>
#include <cfenv>
#include <cmath>
#include <future>
#include <limits>
using namespace toxal::linalg;
namespace {
CsrMatrix chain(std::size_t n){
 std::vector<Triplet> t;for(std::size_t i=0;i<n;++i){t.push_back({i,i,3.});if(i)t.push_back({i,i-1,-1.});if(i+1<n)t.push_back({i,i+1,-1.});}
 return CsrMatrix::from_triplets(n,n,t);
}
bool same(double a,double b){return std::bit_cast<std::uint64_t>(a)==std::bit_cast<std::uint64_t>(b);}
template<class F>bool rejects(F f){try{f();}catch(const std::exception&){return true;}return false;}
}
TOXAL_TEST(partitioned_csr_owner_exchange_repeated_deterministic_products){
 const auto A=chain(513);std::vector<double>x(513);
 PartitionedCsrOperator one(A,contiguous_partition_boundaries(513,1),1);
 PartitionedCsrOperator four(A,contiguous_partition_boundaries(513,4),4),eight(A,contiguous_partition_boundaries(513,8),3);
 TOXAL_REQUIRE(one.metrics().ghost_values==0&&four.metrics().ghost_values==6&&eight.metrics().ghost_values==14);
 TOXAL_REQUIRE(eight.metrics().neighbor_pairs==14&&eight.metrics().logical_ghost_bytes_per_apply==14*sizeof(double)&&eight.metrics().workers==3);
 for(unsigned k=0;k<30;++k){
  for(std::size_t i=0;i<x.size();++i)x[i]=std::sin(.01*static_cast<double>(i)+.3*k)+.1*k;
  auto a=one.apply(x),b=four.apply(x),c=eight.apply(x);const auto y=A.multiply(x);
  for(std::size_t i=0;i<y.size();++i){TOXAL_REQUIRE(same(a.values[i],y[i]));TOXAL_REQUIRE(same(b.values[i],y[i]));TOXAL_REQUIRE(same(c.values[i],y[i]));}
  TOXAL_REQUIRE(same(a.input_output_dot,b.input_output_dot)&&same(a.input_output_dot,c.input_output_dot));
  TOXAL_REQUIRE(same(a.output_l2_norm,b.output_l2_norm)&&same(a.output_l2_norm,c.output_l2_norm));
 }
 auto j1=std::async(std::launch::async,[&]{return eight.apply(x);});
 auto j2=std::async(std::launch::async,[&]{return eight.apply(x);});
 auto r1=j1.get(),r2=j2.get();TOXAL_REQUIRE(r1.values==r2.values&&same(r1.input_output_dot,r2.input_output_dot));
}
TOXAL_TEST(partitioned_csr_order_empty_rows_and_recovery){
 auto A=CsrMatrix::from_triplets(5,5,{{0,0,1e20},{0,1,-1e20},{0,2,1.},{2,0,2.},{4,4,1e308}});
 PartitionedCsrOperator p(A,std::vector<std::size_t>{0,1,3,5},3);
 std::vector<double>x{1.,1.,1.,0.,1e-100};auto r=p.apply(x);auto y=A.multiply(x);
 for(std::size_t i=0;i<y.size();++i)TOXAL_REQUIRE(same(r.values[i],y[i]));
 TOXAL_REQUIRE(r.values[0]==1.&&r.values[1]==0.);
 x[4]=2.;TOXAL_REQUIRE(rejects([&]{(void)p.apply(x);})); // worker phase throws
 x[4]=1e-100;TOXAL_REQUIRE(p.apply(x).values==y); // persistent pool reusable
 x[1]=std::numeric_limits<double>::quiet_NaN();TOXAL_REQUIRE(rejects([&]{(void)p.apply(x);}));
}
TOXAL_TEST(partitioned_csr_bounds_and_rounding_reject){
 auto A=chain(16);auto b=contiguous_partition_boundaries(16,4);
 TOXAL_REQUIRE(rejects([&]{PartitionedCsrOperator p(A,b,33);}));
 TOXAL_REQUIRE(rejects([&]{PartitionedCsrOperator p(A,b,2,10);}));
 TOXAL_REQUIRE(rejects([&]{PartitionedCsrOperator p(A,std::vector<std::size_t>{0,4,4,16});}));
 PartitionedCsrOperator p(A,b,2);std::vector<double>x(16,1.);
 const int old=std::fegetround();if(std::fesetround(FE_UPWARD)==0){bool bad=rejects([&]{(void)p.apply(x);});std::fesetround(old);TOXAL_REQUIRE(bad);}
 TOXAL_REQUIRE(p.apply(x).values==A.multiply(x));
}
