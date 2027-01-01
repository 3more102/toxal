#include "test_framework.hpp"
#include "toxal/linalg/certified_nonlinear_time_residual.hpp"
#include <array>
#include <cfenv>
#include <cmath>
#include <limits>
#include <stdexcept>
using namespace toxal::linalg;
TOXAL_TEST(certified_time_residual_exact_equilibrium_and_source){
 const NonlinearTimeStep s{2,{1,-1},{{0,0,0},{0,0,0}},{{0,1,1}}};
 auto r=certify_nonlinear_graph_time_residual(std::array<double,2>{1,2},std::array{s},std::array<double,4>{1,0,1,0},.125);
 TOXAL_REQUIRE(r.status==CertifiedTimeStatus::Certified&&r.final_error_upper==.125&&r.steps[0].integral_upper==0);
 const NonlinearTimeStep p{1,{2},{{0,0,0}},{}};
 r=certify_nonlinear_graph_time_residual(std::array<double,1>{1},std::array{p},std::array<double,2>{0,2});
 TOXAL_REQUIRE(r.status==CertifiedTimeStatus::Certified&&r.final_error_upper==0);
}
TOXAL_TEST(certified_time_residual_cusp_integral_and_initial_error){
 const NonlinearTimeStep s{1,{2},{{1,0,0}},{}};
 auto r=certify_nonlinear_graph_time_residual(std::array<double,1>{1},std::array{s},std::array<double,2>{-1,1},.125);
 TOXAL_REQUIRE(r.status==CertifiedTimeStatus::Certified);
 TOXAL_REQUIRE(r.steps[0].integral_upper>=.5&&r.steps[0].integral_upper<.500000001);
 TOXAL_REQUIRE(r.final_error_upper>=.625&&r.final_error_upper<.625000001);
}
TOXAL_TEST(certified_time_residual_hinge_fallback_sound_and_tightened){
 const NonlinearTimeStep s{1,{3},{{0,4,0}},{}};
 CertifiedTimeResidualOptions o;o.maximum_outer_leaves=1;
 auto a=certify_nonlinear_graph_time_residual(std::array<double,1>{1},std::array{s},std::array<double,2>{-1,1},0,o);
 TOXAL_REQUIRE(a.status==CertifiedTimeStatus::BudgetLimited&&a.steps[0].ambiguous_leaves==1);
 TOXAL_REQUIRE(a.final_error_upper>=1.125);
 o.maximum_outer_leaves=128;
 auto b=certify_nonlinear_graph_time_residual(std::array<double,1>{1},std::array{s},std::array<double,2>{-1,1},0,o);
 TOXAL_REQUIRE((b.status==CertifiedTimeStatus::Certified||b.status==CertifiedTimeStatus::BudgetLimited));
 TOXAL_REQUIRE(b.final_error_upper>=1.125&&b.final_error_upper<a.final_error_upper);
}
TOXAL_TEST(certified_time_residual_nondyadic_hinge_and_sample_ode){
 const NonlinearTimeStep s{1,{2},{{1,3,.25}},{}};
 const NonlinearImplicitStep d{{1},{2},{{1,3,.25}},{}};
 auto discrete=propagate_nonlinear_implicit_schedule(std::array{d},std::array<double,1>{-1});
 TOXAL_REQUIRE(discrete.status==NonlinearScheduleStatus::Certified);
 const std::array<double,2> ep{-1,discrete.steps[0].representative[0]};
 auto r=certify_nonlinear_graph_time_residual(std::array<double,1>{1},std::array{s},ep);
 TOXAL_REQUIRE(r.status==CertifiedTimeStatus::Certified||r.status==CertifiedTimeStatus::BudgetLimited);
 const double cross=std::log(3./1.75),exact=(2+.75)/4+(.25-(2+.75)/4)*std::exp(-4*(1-cross));
 TOXAL_REQUIRE(std::abs(ep.back()-exact)<=r.final_error_upper);
}
TOXAL_TEST(certified_time_residual_work_range_rounding_withhold){
 const NonlinearTimeStep s{1,{1},{{0,0,0}},{}};
 CertifiedTimeResidualOptions o;o.maximum_total_rate_rows=1;
 auto r=certify_nonlinear_graph_time_residual(std::array<double,1>{1},std::array{s},std::array<double,2>{0,1},0,o);
 TOXAL_REQUIRE(r.status==CertifiedTimeStatus::WorkBudget&&r.steps.empty());
 r=certify_nonlinear_graph_time_residual(std::array<double,1>{std::numeric_limits<double>::denorm_min()},std::array{s},std::array<double,2>{0,0});
 TOXAL_REQUIRE(r.status==CertifiedTimeStatus::ArithmeticRange&&r.steps.empty());
 const int initial=std::fegetround();
 if(std::fesetround(FE_UPWARD)==0){
  r=certify_nonlinear_graph_time_residual(std::array<double,1>{1},std::array{s},std::array<double,2>{0,1});
  std::fesetround(initial);
  TOXAL_REQUIRE(r.status==CertifiedTimeStatus::ArithmeticUnsupported);
 }
}
TOXAL_TEST(certified_time_residual_hidden_small_positive_term_not_zero){
    // Exact residual 2^-100 is erased by ordinary nearest arithmetic in
    // (1 + 2^-100) - 1. Outward row arithmetic must still enclose it.
    const NonlinearTimeStep s{1,{1},{{1,0x1p-100,0}},{}};
    auto r=certify_nonlinear_graph_time_residual(std::array<double,1>{1},std::array{s},std::array<double,2>{1,1});
    TOXAL_REQUIRE(r.status==CertifiedTimeStatus::Certified||r.status==CertifiedTimeStatus::BudgetLimited);
    TOXAL_REQUIRE(r.final_error_upper>=0x1p-100&&r.final_error_upper>0);
    TOXAL_REQUIRE((1.+0x1p-100)-1.==0);
}
