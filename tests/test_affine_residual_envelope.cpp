#include "test_framework.hpp"
#include "toxal/linalg/affine_residual_envelope.hpp"
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
using namespace toxal::linalg;
TOXAL_TEST(affine_envelope_absolute_cusp_exact){
 const auto r=integrate_absolute_affine_envelope(std::array<AffineEndpointLine,1>{{{-1,1}}});
 TOXAL_REQUIRE(r.status==TimeResidualStatus::Available&&r.active_segments==2);
 TOXAL_REQUIRE(r.integral==.5L&&r.trapezoid==1);
}
TOXAL_TEST(affine_envelope_parallel_duplicate_and_switch){
 const std::array<AffineEndpointLine,4> a{{{3,0},{0,3},{3,0},{1,1}}};
 const auto r=integrate_absolute_affine_envelope(a);
 TOXAL_REQUIRE(r.status==TimeResidualStatus::Available&&r.active_segments==2);
 TOXAL_REQUIRE(r.integral==2.25L&&r.trapezoid==3);
 const auto zero=integrate_absolute_affine_envelope(std::array<AffineEndpointLine,2>{});
 TOXAL_REQUIRE(zero.status==TimeResidualStatus::Available&&zero.integral==0&&zero.active_segments==1);
}
TOXAL_TEST(affine_envelope_near_edge_and_dynamic_range){
 const auto r=integrate_absolute_affine_envelope(std::array<AffineEndpointLine,2>{{{1,1},{0,1+0x1p-20L}}});
 TOXAL_REQUIRE(r.status==TimeResidualStatus::Available&&r.active_segments==2);
 const long double expected=1+.5L*0x1p-20L*0x1p-20L/(1+0x1p-20L);
 TOXAL_REQUIRE(std::abs(r.integral-expected)<1e-17L);
 const auto large=integrate_absolute_affine_envelope(std::array<AffineEndpointLine,1>{{{-1e300L,1e300L}}});
 TOXAL_REQUIRE(large.status==TimeResidualStatus::Available&&large.integral>4.999e299L&&large.integral<5.001e299L);
}
TOXAL_TEST(affine_envelope_native_graph_cusp_tighter){
 // Unactivated scalar graph: u(t)=-1+2t, C=1, sink=1, q=2,
 // normalized residual = -1+2t. Exact integral 1/2 vs chord 1.
 const NonlinearTimeStep s{1,{2},{{1,0,0}},{}};
 const auto r=audit_nonlinear_graph_time_envelope(std::array<double,1>{1},std::array{s},std::array<double,2>{-1,1});
 TOXAL_REQUIRE(r.status==TimeResidualStatus::Available&&r.steps[0].active_segments==2);
 TOXAL_REQUIRE(r.final_estimate==.5L&&r.steps[0].trapezoid_estimate==1);
}
TOXAL_TEST(affine_envelope_budget_nonfinite_and_no_partial){
 const auto r=integrate_absolute_affine_envelope(std::array<AffineEndpointLine,2>{{{1,2},{1,3}}},3);
 TOXAL_REQUIRE(r.status==TimeResidualStatus::WorkBudget);
 bool bad=false;try{(void)integrate_absolute_affine_envelope(std::array<AffineEndpointLine,1>{{{0,std::numeric_limits<long double>::infinity()}}});}catch(const std::invalid_argument&){bad=true;}TOXAL_REQUIRE(bad);
 const NonlinearTimeStep s{1,{2},{{1,0,0}},{}};
 const auto b=audit_nonlinear_graph_time_envelope(std::array<double,1>{1},std::array{s},std::array<double,2>{-1,1},0,5);
 TOXAL_REQUIRE(b.status==TimeResidualStatus::WorkBudget&&b.steps.empty());
}
