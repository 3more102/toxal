#include "test_framework.hpp"
#include "toxal/linalg/csr_schur_certificate.hpp"
#include <array>
#include <stdexcept>
using namespace toxal::linalg;
TOXAL_TEST(schur_passive_and_negative_direction){
 auto a=CsrMatrix::from_triplets(1,1,{{0,0,2}});
 std::array<double,2>b{2,-2},x{1,-1},z{1,1};
 std::array<double,4>c{3,-2,-2,3};
 auto r=certify_csr_schur(a,2,b,c,x,{},{},z);
 TOXAL_REQUIRE(r.status==SchurStatus::Enclosed&&r.sign==SchurSign::NonnegativeVerified);
 TOXAL_REQUIRE(r.direction_lower<=2&&r.direction_upper>=2);
 c={1,-2,-2,1};r=certify_csr_schur(a,2,b,c,x,{},{},z);
 TOXAL_REQUIRE(r.sign==SchurSign::NegativeDirectionVerified&&r.direction_upper<0);
 TOXAL_REQUIRE(r.direction_lower<=-2&&r.direction_upper>=-2);
}
TOXAL_TEST(schur_insufficient_trial_abstains_without_false_negative){
 auto a=CsrMatrix::from_triplets(2,2,{{0,0,2},{0,1,1},{1,0,1},{1,1,2}});
 std::array<double,2>b{3,3},x{},z{1,0};std::array<double,1>c{7},probe{1};
 auto r=certify_csr_schur(a,1,b,c,x,{},{},probe);
 TOXAL_REQUIRE(r.status==SchurStatus::Enclosed&&r.sign==SchurSign::Undetermined);
 TOXAL_REQUIRE(r.direction_lower<=1&&r.direction_upper>=1);
 x={1,1};r=certify_csr_schur(a,1,b,c,x,{},{},probe);
 TOXAL_REQUIRE(r.sign==SchurSign::NonnegativeVerified);
}
TOXAL_TEST(schur_weighted_port_witness_and_exact_zero){
 auto a=CsrMatrix::from_triplets(1,1,{{0,0,1}});
 std::array<double,2>b{},x{},w{3,1};std::array<double,4>c{1,2,2,9};
 auto r=certify_csr_schur(a,2,b,c,x);
 TOXAL_REQUIRE(r.sign==SchurSign::Undetermined);
 r=certify_csr_schur(a,2,b,c,x,{},w);
 TOXAL_REQUIRE(r.sign==SchurSign::NonnegativeVerified);
 c={};r=certify_csr_schur(a,2,b,c,x);
 TOXAL_REQUIRE(r.sign==SchurSign::NonnegativeVerified&&r.lower==std::vector<double>(4,0)&&r.upper==r.lower);
}
TOXAL_TEST(schur_exact_near_cancellation_is_not_claimed_passive){
 auto a=CsrMatrix::from_triplets(1,1,{{0,0,3}});
 std::array<double,1>b{1},x{1./3},c{1./3},z{1};
 auto r=certify_csr_schur(a,1,b,c,x,{},{},z);
 TOXAL_REQUIRE(r.status==SchurStatus::Enclosed&&r.sign!=SchurSign::NonnegativeVerified);
 TOXAL_REQUIRE(r.direction_lower<=-1e-17&&r.direction_upper>=-2e-17);
}
TOXAL_TEST(schur_invalid_shape_and_unverified_interior){
 auto a=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,2},{1,0,2},{1,1,1}});
 std::array<double,4>b{},x{},c{};std::array<double,2>z{};
 auto r=certify_csr_schur(a,2,b,c,x);
 TOXAL_REQUIRE(r.status==SchurStatus::InteriorUnverified&&r.lower.empty());
 bool invalid=false;try{(void)certify_csr_schur(a,2,b,c,x,{},{},z);}catch(const std::invalid_argument&){invalid=true;}
 TOXAL_REQUIRE(invalid);
 c[1]=1;invalid=false;try{(void)certify_csr_schur(a,2,b,c,x);}catch(const std::invalid_argument&){invalid=true;}
 TOXAL_REQUIRE(invalid);
}
