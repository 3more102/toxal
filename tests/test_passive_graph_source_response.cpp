#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_source_response.hpp"
#include <array>
#include <cfenv>
#include <cmath>
#include <limits>
using namespace toxal::linalg;
TOXAL_TEST(source_response_scalar_threshold_crossing){
 const std::array<ThresholdSink,1>s{{{1,3,2}}};
 auto r=enclose_nonlinear_graph_source_response(s,{},std::array<double,1>{1},std::array<double,1>{7});
 TOXAL_REQUIRE(r.status==GraphSourceResponseStatus::CertifiedComparison);
 TOXAL_REQUIRE(r.crossing==1&&r.lower[0]<=2.25&&r.upper[0]>=2.25);
 TOXAL_REQUIRE(r.secant_sink_lower[0]<=8.L/3&&r.secant_sink_upper[0]>=8.L/3);
 TOXAL_REQUIRE(r.lower[0]>=r.direct_lower[0]&&r.upper[0]<=r.direct_upper[0]);
}
TOXAL_TEST(source_response_signed_inverse_positive_split){
 const std::array<ThresholdSink,2>s{{{1,0,0},{1,0,0}}};
 const std::array<PassiveGraphLink,1>e{{{0,1,1}}};
 auto r=enclose_nonlinear_graph_source_response(s,e,std::array<double,2>{0,0},std::array<double,2>{1,-1});
 TOXAL_REQUIRE(r.status==GraphSourceResponseStatus::CertifiedComparison&&r.comparison_solves==4);
 TOXAL_REQUIRE(r.lower[0]<=1.L/3&&r.upper[0]>=1.L/3);
 TOXAL_REQUIRE(r.lower[1]<=-1.L/3&&r.upper[1]>=-1.L/3);
}
TOXAL_TEST(source_response_tiny_change_large_active_equilibrium){
 const std::array<ThresholdSink,1>s{{{1.25,1.5,0}}};
 const double a=0x1p40,b=std::nextafter(a,std::numeric_limits<double>::infinity());
 auto r=enclose_nonlinear_graph_source_response(s,{},std::array<double,1>{a},std::array<double,1>{b});
 TOXAL_REQUIRE(r.status==GraphSourceResponseStatus::CertifiedComparison&&r.active==1);
 const long double truth=(static_cast<long double>(b)-a)/2.75L;
 TOXAL_REQUIRE(r.lower[0]<=truth&&r.upper[0]>=truth);
 TOXAL_REQUIRE(r.upper[0]-r.lower[0] < r.direct_upper[0]-r.direct_lower[0]);
}
TOXAL_TEST(source_response_budget_direct_and_identical){
 const std::array<ThresholdSink,1>s{{{1,3,2}}};
 GraphSourceResponseOptions o;o.maximum_comparison_solves=0;
 auto r=enclose_nonlinear_graph_source_response(s,{},std::array<double,1>{1},std::array<double,1>{7},o);
 TOXAL_REQUIRE(r.status==GraphSourceResponseStatus::CertifiedDirectOnly&&r.comparison_solves==0);
 TOXAL_REQUIRE(r.lower==r.direct_lower&&r.upper==r.direct_upper&&r.lower[0]<=2.25&&r.upper[0]>=2.25);
 r=enclose_nonlinear_graph_source_response(s,{},std::array<double,1>{3},std::array<double,1>{3});
 TOXAL_REQUIRE(r.status==GraphSourceResponseStatus::CertifiedDirectOnly&&r.lower[0]==0&&r.upper[0]==0&&r.endpoint_solves==1);
}
TOXAL_TEST(source_response_nonrepresentable_exact_delta_enclosed){
 const std::array<ThresholdSink,1>s{{{1,0,0}}};
 auto r=enclose_nonlinear_graph_source_response(s,{},std::array<double,1>{0x1p-100},std::array<double,1>{1});
 TOXAL_REQUIRE(r.status==GraphSourceResponseStatus::CertifiedComparison);
 // True delta strictly below 1, even though native nearest subtraction is1.
 TOXAL_REQUIRE(r.lower[0]<1&&r.upper[0]>=1);
}
TOXAL_TEST(source_response_ungrounded_and_rounding_withhold){
 const std::array<ThresholdSink,1>s{{{0,1,0}}};
 auto r=enclose_nonlinear_graph_source_response(s,{},std::array<double,1>{1},std::array<double,1>{2});
 TOXAL_REQUIRE(r.status==GraphSourceResponseStatus::EndpointsUnavailable&&r.lower.empty());
 const int mode=std::fegetround();
 if(std::fesetround(FE_UPWARD)==0){
  const std::array<ThresholdSink,1>t{{{1,0,0}}};
  r=enclose_nonlinear_graph_source_response(t,{},std::array<double,1>{1},std::array<double,1>{2});
  std::fesetround(mode);
  TOXAL_REQUIRE(r.status==GraphSourceResponseStatus::ArithmeticUnsupported&&r.lower.empty());
 }
}
