#include "test_framework.hpp"
#include "toxal/linalg/nonlinear_graph_time_residual.hpp"
#include <array>
#include <cmath>
#include <stdexcept>
using namespace toxal::linalg;
TOXAL_TEST(nonlinear_time_residual_exact_affine_source){
 NonlinearTimeStep step{1,{2},{{0,0,0}},{}};
 const auto r=audit_nonlinear_graph_time_residual(std::array<double,1>{1},std::array{step},std::array<double,2>{0,2});
 TOXAL_REQUIRE(r.status==TimeResidualStatus::Available&&r.final_error_estimate==0&&r.steps[0].intervals==1);
}
TOXAL_TEST(nonlinear_time_residual_hinge_split_exact_estimate){
 NonlinearTimeStep step{1,{3},{{0,4,0}},{}};
 const auto r=audit_nonlinear_graph_time_residual(std::array<double,1>{1},std::array{step},std::array<double,2>{-1,1});
 TOXAL_REQUIRE(r.status==TimeResidualStatus::Available&&r.steps[0].intervals==2);
 TOXAL_REQUIRE(r.steps[0].supremum_rate==3&&r.steps[0].rectangle_estimate==3&&r.final_error_estimate==1.5L);
}
TOXAL_TEST(nonlinear_time_residual_actual_native_implicit_trajectory){
 const NonlinearImplicitStep discrete{{2},{0},{{1,0,0}},{}};
 const std::array steps{discrete,discrete};
 const auto result=propagate_nonlinear_implicit_schedule(steps,std::array<double,1>{1});
 TOXAL_REQUIRE(result.status==NonlinearScheduleStatus::Certified);
 std::array<double,3> endpoints{1,result.steps[0].representative[0],result.steps[1].representative[0]};
 const NonlinearTimeStep continuous{.5,{0},{{1,0,0}},{}};
 const auto r=audit_nonlinear_graph_time_residual(std::array<double,1>{1},std::array{continuous,continuous},endpoints,.001);
 TOXAL_REQUIRE(r.status==TimeResidualStatus::Available);
 TOXAL_REQUIRE(std::abs(endpoints.back()-std::exp(-1.0))<=r.final_error_estimate);
 TOXAL_REQUIRE(r.final_error_estimate>0&&r.final_error_estimate<.3L);
}
TOXAL_TEST(nonlinear_time_residual_multi_node_passive_equilibrium){
 const NonlinearTimeStep s{2,{1,-1},{{0,0,0},{0,0,0}},{{0,1,1}}};
 const auto r=audit_nonlinear_graph_time_residual(std::array<double,2>{1,2},std::array{s},std::array<double,4>{1,0,1,0},.01);
 TOXAL_REQUIRE(r.status==TimeResidualStatus::Available&&r.steps[0].supremum_rate==0);
 TOXAL_REQUIRE(r.final_error_estimate==static_cast<long double>(.01));
}
TOXAL_TEST(nonlinear_time_residual_budget_invalid_and_no_partial){
 NonlinearTimeStep s{1,{3},{{0,4,0}},{}};
 auto r=audit_nonlinear_graph_time_residual(std::array<double,1>{1},std::array{s,s},std::array<double,3>{-1,1,2},0,7);
 TOXAL_REQUIRE(r.status==TimeResidualStatus::WorkBudget&&r.steps.empty());
 bool invalid=false;try{(void)audit_nonlinear_graph_time_residual(std::array<double,1>{0},std::array{s},std::array<double,2>{0,1});}catch(const std::invalid_argument&){invalid=true;}
 TOXAL_REQUIRE(invalid);
 invalid=false;s.sinks[0].activated=-1;try{(void)audit_nonlinear_graph_time_residual(std::array<double,1>{1},std::array{s},std::array<double,2>{0,1});}catch(const std::invalid_argument&){invalid=true;}
 TOXAL_REQUIRE(invalid);
}
