#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_relaxation.hpp"
#include <cmath>
using namespace toxal::linalg;
TOXAL_TEST(graph_relaxation_scalar_and_disconnected){
 auto r=enclose_graph_relaxation_rate(std::vector<double>{2,1e6},std::vector<double>{3,1},{});
 TOXAL_REQUIRE(r.status==GraphRelaxationStatus::Certified&&r.components==2&&r.rate.lower<=1e-6&&r.rate.upper>=1e-6&&r.time_constant.lower<=1e6&&r.time_constant.upper>=1e6);
}
TOXAL_TEST(graph_relaxation_path_inverse_iteration){
 std::vector<double>c{1,1,1},s{1,0,1};std::vector<PassiveGraphLink>e{{0,1,1},{1,2,1}};
 auto r=enclose_graph_relaxation_rate(c,s,e);double exact=2-std::sqrt(2.);
 TOXAL_REQUIRE(r.status==GraphRelaxationStatus::Certified&&r.rate.lower<=exact&&r.rate.upper>=exact&&r.history.size()>1);
 TOXAL_REQUIRE(r.rate.upper-r.rate.lower<1e-8);
}
TOXAL_TEST(graph_relaxation_exact_small_grounding_hidden_cancellation){
 double t=0x1p-100;
 auto r=certify_graph_relaxation_rate(std::vector<double>{1,1},std::vector<double>{t,t},std::vector<PassiveGraphLink>{{0,1,1}},std::vector<double>{1,1});
 TOXAL_REQUIRE(r.status==GraphRelaxationStatus::Certified&&r.rate.lower>0&&r.rate.lower<=t&&r.rate.upper>=t);
}
TOXAL_TEST(graph_relaxation_ungrounded_and_work_budget){
 std::vector<double>c{1,1},s{1,0};
 auto r=enclose_graph_relaxation_rate(c,s,{});
 TOXAL_REQUIRE(r.status==GraphRelaxationStatus::Ungrounded&&r.history.empty());
 GraphRelaxationOptions o;o.maximum_work=1;
 r=enclose_graph_relaxation_rate(c,s,std::vector<PassiveGraphLink>{{0,1,1}},o);
 TOXAL_REQUIRE(r.status==GraphRelaxationStatus::WorkBudget&&r.history.empty());
}
TOXAL_TEST(graph_relaxation_wide_is_not_target){
 GraphRelaxationOptions o;o.maximum_iterations=1;
 auto r=enclose_graph_relaxation_rate(std::vector<double>{1,1},std::vector<double>{1,4},std::vector<PassiveGraphLink>{{0,1,1}},o);
 double exact=(7-std::sqrt(13.))/2;
 TOXAL_REQUIRE(r.status==GraphRelaxationStatus::WideCertified&&r.rate.lower<=exact&&r.rate.upper>=exact&&r.history.size()==1);
}
