#include "test_framework.hpp"
#include "toxal/linalg/reliable_cg_refinement.hpp"
#include <array>
#include <cmath>
#include <cfenv>
#include <limits>
using namespace toxal::linalg;
TOXAL_TEST(reliable_cg_rejects_rounded_false_zero_when_no_representable_solution){
 auto A=CsrMatrix::from_triplets(1,1,{{0,0,3}});
 std::array<double,1>b{1},x{1./3};
 SolverOptions old{10,0,1e-20,PreconditionerType::None};
 auto legacy=solve_conjugate_gradient(A,b,old,x);
 TOXAL_REQUIRE(legacy.converged&&legacy.residual_norm==0);
 const auto r=exact_csr_residual(A,b,x);
 TOXAL_REQUIRE(r[0]==0x1p-54);
 RefinedCgOptions o;o.relative_tolerance=0;o.absolute_tolerance=1e-20;
 auto refined=solve_refined_conjugate_gradient(A,b,o,x);
 TOXAL_REQUIRE(!refined.converged&&refined.status==RefinedCgStatus::RepresentableStagnation);
 TOXAL_REQUIRE(refined.final_exact_residual==0x1p-54);
}
TOXAL_TEST(reliable_cg_recovers_representable_hidden_spd_direction){
 const double d=0x1p52,q=d-1;
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,d},{0,1,q},{1,0,q},{1,1,d}});
 std::array<double,2>b{d,q},x{1.25,-.25};
 SolverOptions old{10,0,1e-15,PreconditionerType::None};
 auto legacy=solve_conjugate_gradient(A,b,old,x);
 TOXAL_REQUIRE(legacy.converged&&legacy.residual_norm==0);
 auto residual=exact_csr_residual(A,b,x);
 TOXAL_REQUIRE(residual[0]==-.25&&residual[1]==.25);
 RefinedCgOptions o;o.relative_tolerance=0;o.absolute_tolerance=1e-15;o.preconditioner=PreconditionerType::None;
 auto r=solve_refined_conjugate_gradient(A,b,o,x);
 TOXAL_REQUIRE(r.converged&&r.final_exact_residual==0);
 TOXAL_REQUIRE(r.solution[0]==1&&r.solution[1]==0);
 TOXAL_REQUIRE(r.total_inner_iterations==1);
}
TOXAL_TEST(exact_csr_residual_handles_empty_rows_overflowing_products_and_cancellation){
 auto A=CsrMatrix::from_triplets(3,2,{{1,0,1e308},{1,1,-1e308},{2,0,3}});
 std::array<double,3>b{5,2,1};std::array<double,2>x{2,2};
 auto r=exact_csr_residual(A,b,x);
 TOXAL_REQUIRE(r[0]==5&&r[1]==2&&r[2]==-5);
}
TOXAL_TEST(reliable_cg_monotone_partial_correction_and_iteration_limit){
 auto A=CsrMatrix::from_triplets(3,3,{{0,0,4},{0,1,-1},{1,0,-1},{1,1,4},{1,2,-1},{2,1,-1},{2,2,4}});
 std::array<double,3>b{1,2,3};RefinedCgOptions o;o.maximum_outer_iterations=2;o.maximum_inner_iterations=1;
 o.relative_tolerance=1e-14;o.absolute_tolerance=1e-15;
 auto r=solve_refined_conjugate_gradient(A,b,o);
 TOXAL_REQUIRE(!r.converged&&r.status==RefinedCgStatus::OuterLimit);
 TOXAL_REQUIRE(r.steps.size()==2&&r.final_exact_residual<r.initial_exact_residual);
 for(auto s:r.steps)TOXAL_REQUIRE(s.accepted&&s.accepted_exact_residual<s.previous_exact_residual);
}
TOXAL_TEST(reliable_cg_inner_breakdown_does_not_accept_invalid_direction){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,2},{1,0,2},{1,1,1}});
 std::array<double,2>b{1,-1};RefinedCgOptions o;
 auto r=solve_refined_conjugate_gradient(A,b,o);
 TOXAL_REQUIRE(!r.converged&&r.status==RefinedCgStatus::InnerBreakdown);
 TOXAL_REQUIRE(r.solution[0]==0&&r.solution[1]==0);
}
TOXAL_TEST(reliable_cg_validates_symmetry_and_rounding){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,.5},{1,1,1}});
 std::array<double,2>b{1,1};bool bad=false;
 try{(void)solve_refined_conjugate_gradient(A,b);}catch(const std::invalid_argument&){bad=true;}
 TOXAL_REQUIRE(bad);
 int prior=std::fegetround();if(std::fesetround(FE_UPWARD)==0){
  bad=false;try{(void)exact_csr_residual(A,b,b);}catch(const std::invalid_argument&){bad=true;}
  std::fesetround(prior);TOXAL_REQUIRE(bad);
 }
}
