#include "test_framework.hpp"
#include "toxal/linalg/csr_condition_bounds.hpp"
#include <cfenv>
#include <cmath>
using namespace toxal::linalg;
TOXAL_TEST(condition_bounds_diagonal_extreme_condition){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,1},{1,1,1e-12}});
 const auto r=estimate_symmetric_csr_condition_bounds(A);
 const long double exact=1.L/static_cast<long double>(1e-12);
 TOXAL_REQUIRE(r.condition_upper.has_value()&&r.condition_lower<=exact&&*r.condition_upper>=exact);
 TOXAL_REQUIRE(r.condition_lower>.999999999*exact&&*r.condition_upper<1.000000001*exact);
}
TOXAL_TEST(condition_bounds_exact_null_witness_without_solver_claim){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,1},{1,0,1},{1,1,1}});
 const auto r=estimate_symmetric_csr_condition_bounds(A);
 TOXAL_REQUIRE(r.exact_null_witness&&!r.condition_upper&&std::isinf(r.condition_lower));
 TOXAL_REQUIRE(r.lower_witness.size()==2&&r.lower_witness[0]==-r.lower_witness[1]);
 TOXAL_REQUIRE(r.native_probe_solves==0);
}
TOXAL_TEST(condition_bounds_scaled_comparison_witness_enables_upper){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,-2},{1,0,-2},{1,1,5}});
 CsrConditionOptions o;o.try_comparison_scaled_witness=false;
 const auto no=estimate_symmetric_csr_condition_bounds(A,o);TOXAL_REQUIRE(!no.condition_upper);
 o.try_comparison_scaled_witness=true;const auto yes=estimate_symmetric_csr_condition_bounds(A,o);
 TOXAL_REQUIRE(yes.upper_uses_scaled_witness&&yes.condition_upper&&yes.condition_lower<=49&&*yes.condition_upper>=49);
 TOXAL_REQUIRE(*yes.condition_upper<49.000001);
}
TOXAL_TEST(condition_bounds_non_comparison_dominant_spd_abstains_upper){
 std::vector<Triplet> t;for(std::size_t i=0;i<3;++i)for(std::size_t j=0;j<3;++j)t.push_back({i,j,i==j?1.:.9});
 auto A=CsrMatrix::from_triplets(3,3,t);auto r=estimate_symmetric_csr_condition_bounds(A);
 TOXAL_REQUIRE(!r.exact_null_witness&&!r.condition_upper);
 TOXAL_REQUIRE(r.condition_lower>20);
}
TOXAL_TEST(condition_bounds_common_scale_covariance){
 for(double s:{1e-200,1e200}){
  auto A=CsrMatrix::from_triplets(2,2,{{0,0,s},{1,1,2*s}});
  auto r=estimate_symmetric_csr_condition_bounds(A);
  TOXAL_REQUIRE(r.condition_upper&&r.condition_lower<=2&&*r.condition_upper>=2);
  TOXAL_REQUIRE(r.condition_lower>1.999999999&&*r.condition_upper<2.000000001);
 }
}
TOXAL_TEST(condition_bounds_validation_and_rounding_gate){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,.5},{1,1,1}});
 bool bad=false;try{(void)estimate_symmetric_csr_condition_bounds(A);}catch(const std::invalid_argument&){bad=true;}
 TOXAL_REQUIRE(bad);A=CsrMatrix::from_triplets(1,1,{{0,0,1}});
 auto prior=std::fegetround();
 if(std::fesetround(FE_UPWARD)==0){
  bad=false;try{(void)estimate_symmetric_csr_condition_bounds(A);}catch(const std::invalid_argument&){bad=true;}
  std::fesetround(prior);TOXAL_REQUIRE(bad);
 }
}
