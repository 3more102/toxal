#include "test_framework.hpp"
#include "toxal/linalg/csr_goal_certificate.hpp"
#include <array>
#include <limits>
#include <cmath>
#include <cfenv>
#include <stdexcept>
using namespace toxal::linalg;
TOXAL_TEST(csr_goal_exact_dual_tightens){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,2},{1,1,4}});
 std::array<double,2>b{2,8},c{2,-4},x{0,0},z{1,-1},zero{};
 auto p=certify_csr_goal(A,b,c,x,zero),q=certify_csr_goal(A,b,c,x,z);
 TOXAL_REQUIRE(p.status==GoalCertificateStatus::Certified&&q.status==GoalCertificateStatus::Certified);
 TOXAL_REQUIRE(q.lower<=-6&&q.upper>=-6&&q.error_radius==0);
 TOXAL_REQUIRE(q.upper-q.lower<p.upper-p.lower);
}
TOXAL_TEST(csr_goal_weighted_coercivity_when_plain_fails){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,2},{1,0,2},{1,1,9}});
 std::array<double,2>b{3,11},c{1,1},x{0,0},z{0,0},w{3,1};
 auto p=certify_csr_goal(A,b,c,x,z),q=certify_csr_goal(A,b,c,x,z,w);
 TOXAL_REQUIRE(p.status==GoalCertificateStatus::CoercivityUnverified);
 TOXAL_REQUIRE(q.status==GoalCertificateStatus::Certified&&q.lower<=2&&q.upper>=2);
}
TOXAL_TEST(csr_goal_hidden_residual_and_exact_dual){
 auto A=CsrMatrix::from_triplets(1,1,{{0,0,3}});
 std::array<double,1>b{1},c{3},x{1./3},z{1};
 auto q=certify_csr_goal(A,b,c,x,z);
 TOXAL_REQUIRE(q.status==GoalCertificateStatus::Certified&&q.lower<=1&&q.upper>=1);
 TOXAL_REQUIRE(q.primal_weighted_norm_upper>0&&q.error_radius==0);
}
TOXAL_TEST(csr_goal_indefinite_and_arithmetic_range){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,2},{1,0,2},{1,1,1}});
 std::array<double,2>b{1,1},x{};
 TOXAL_REQUIRE(certify_csr_goal(A,b,b,x,x).status==GoalCertificateStatus::CoercivityUnverified);
 auto B=CsrMatrix::from_triplets(2,2,{{0,0,1},{1,1,1}});
 b={1e308,1e308};
 TOXAL_REQUIRE(certify_csr_goal(B,b,b,x,x).status==GoalCertificateStatus::ArithmeticRange);
}
TOXAL_TEST(csr_goal_exact_zero_and_sparse_empty_rows){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,2},{1,1,3}});
 std::array<double,2>b{2,3},c{0,0},x{1,1},z{};
 auto q=certify_csr_goal(A,b,c,x,z);
 TOXAL_REQUIRE(q.status==GoalCertificateStatus::Certified&&q.lower==0&&q.upper==0);
 auto B=CsrMatrix::from_triplets(2,2,{{0,0,1}});
 TOXAL_REQUIRE(certify_csr_goal(B,b,c,x,z).status==GoalCertificateStatus::CoercivityUnverified);
}

TOXAL_TEST(csr_goal_underflowed_nonzero_residual_is_not_exact_zero){
 const double t=std::numeric_limits<double>::denorm_min();
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,t},{1,0,t},{1,1,1}});
 std::array<double,2>b{0,.5},c{0,1},x{0,.5},z{};
 auto q=certify_csr_goal(A,b,c,x,z);
 TOXAL_REQUIRE(q.status==GoalCertificateStatus::Certified&&q.primal_weighted_norm_upper>0);
 TOXAL_REQUIRE(q.lower<=.5&&q.upper>=.5);
}
TOXAL_TEST(csr_goal_invalid_arguments_and_non_nearest_rounding){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,2},{0,1,1},{1,1,2}});
 auto B=CsrMatrix::from_triplets(2,2,{{0,0,2},{1,1,2}});
 std::array<double,2>b{1,1},x{},w{1,0};
 bool nonsym=false,weight=false,round=false;
 try{(void)certify_csr_goal(A,b,b,x,x);}catch(const std::invalid_argument&){nonsym=true;}
 try{(void)certify_csr_goal(B,b,b,x,x,w);}catch(const std::invalid_argument&){weight=true;}
 const int prior=std::fegetround();
 if(std::fesetround(FE_DOWNWARD)==0){
  try{(void)certify_csr_goal(B,b,b,x,x);}catch(const std::invalid_argument&){round=true;}
  std::fesetround(prior);
 }else round=true;
 TOXAL_REQUIRE(nonsym&&weight&&round);
}
