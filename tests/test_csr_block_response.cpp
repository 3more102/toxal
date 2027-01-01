#include "test_framework.hpp"
#include "toxal/linalg/csr_block_response.hpp"
#include <array>
#include <stdexcept>
#include <limits>
#include <cmath>
using namespace toxal::linalg;
namespace {
double combination(std::span<const double>a,std::span<const double>v){
 double result=0;for(std::size_t i=0;i<v.size();++i)for(std::size_t j=0;j<v.size();++j)result+=v[i]*a[i*v.size()+j]*v[j];return result;
}
}
TOXAL_TEST(block_response_exact_fields_and_signed_combinations){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,2},{1,1,4}});
 std::array<double,4>b{2,8,4,-4},x{1,2,2,-1}; // K = [18,-4;-4,12]
 auto r=certify_csr_block_response(A,2,b,x);
 TOXAL_REQUIRE(r.status==BlockResponseStatus::Certified&&r.lower.size()==4&&r.upper.size()==4);
 TOXAL_REQUIRE(r.residual_upper==std::vector<double>(4,0));
 TOXAL_REQUIRE(r.lower[0]<=18&&r.upper[0]>=18&&r.lower[3]<=12&&r.upper[3]>=12);
 std::array<double,2>v{2,-3};TOXAL_REQUIRE(combination(r.lower,v)<=228+1e-12&&combination(r.upper,v)>=228-1e-12);
}
TOXAL_TEST(block_response_duplicate_rhs_preserves_correlation){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,1},{1,1,1}});
 std::array<double,4>b{1,1,1,1},x{};
 auto r=certify_csr_block_response(A,2,b,x);
 TOXAL_REQUIRE(r.status==BlockResponseStatus::Certified);
 std::array<double,2>v{1,-1},u{1,1};
 TOXAL_REQUIRE(combination(r.lower,v)<=0&&combination(r.upper,v)<1e-12);
 TOXAL_REQUIRE(combination(r.upper,u)>=8&&r.upper[1]>1.99&&r.upper[1]==r.upper[2]);
}
TOXAL_TEST(block_response_weighted_witness_and_zero_column){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,2},{1,0,2},{1,1,9}});
 std::array<double,4>b{3,11,0,0},x{1,1,0,0};
 std::array<double,2>w{3,1};
 TOXAL_REQUIRE(certify_csr_block_response(A,2,b,x).status==BlockResponseStatus::CoercivityUnverified);
 auto r=certify_csr_block_response(A,2,b,x,w);
 TOXAL_REQUIRE(r.status==BlockResponseStatus::Certified&&r.lower[0]<=14&&r.upper[0]>=14);
 TOXAL_REQUIRE(r.lower[1]==0&&r.upper[1]==0&&r.lower[3]==0&&r.upper[3]==0);
}
TOXAL_TEST(block_response_hidden_residual_and_rounding_range){
 auto A=CsrMatrix::from_triplets(1,1,{{0,0,3}});
 std::array<double,1>b{1},x{1./3};
 auto r=certify_csr_block_response(A,1,b,x);
 TOXAL_REQUIRE(r.status==BlockResponseStatus::Certified&&r.residual_upper[0]>0&&r.lower[0]<=1./3&&r.upper[0]>=1./3);
 b={1e308};x={0};
 TOXAL_REQUIRE(certify_csr_block_response(A,1,b,x).status==BlockResponseStatus::ArithmeticRange);
}
TOXAL_TEST(block_response_nonempty_invalid_symmetry_and_positive_weights){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,1},{1,1,2}});
 auto B=CsrMatrix::from_triplets(2,2,{{0,0,1},{1,1,2}});
 std::array<double,2>b{1,1},x{},w{0,1};
 bool nonsym=false,weight=false,shape=false;
 try{(void)certify_csr_block_response(A,1,b,x);}catch(const std::invalid_argument&){nonsym=true;}
 try{(void)certify_csr_block_response(B,1,b,x,w);}catch(const std::invalid_argument&){weight=true;}
 try{(void)certify_csr_block_response(B,17,b,x);}catch(const std::invalid_argument&){shape=true;}
 TOXAL_REQUIRE(nonsym&&weight&&shape);
}
TOXAL_TEST(block_response_exact_all_zero_and_indefinite){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,1},{1,1,1}});
 std::array<double,4>v{};
 const auto r=certify_csr_block_response(A,2,v,v);
 TOXAL_REQUIRE(r.status==BlockResponseStatus::Certified&&r.lower==std::vector<double>(4,0)&&r.upper==r.lower&&r.residual_upper==r.lower);
 auto B=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,2},{1,0,2},{1,1,1}});
 TOXAL_REQUIRE(certify_csr_block_response(B,2,v,v).status==BlockResponseStatus::CoercivityUnverified);
}
