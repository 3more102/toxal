#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_uniformization.hpp"
#include <cmath>
#include <stdexcept>
using namespace toxal::linalg;
TOXAL_TEST(passive_uniformization_single_sink){
 auto r=propagate_passive_graph(std::vector<double>{2},std::vector<double>{3},{},std::vector<double>{8},4);
 TOXAL_REQUIRE(r.status==PassiveGraphStatus::Converged&&r.field.size()==1);
 TOXAL_REQUIRE(std::abs(r.field[0]-8*std::exp(-6.))<=r.truncation_bound+1e-14);
}
TOXAL_TEST(passive_uniformization_two_node_conservation){
 std::vector<PassiveGraphLink> e{{0,1,2}};
 auto r=propagate_passive_graph(std::vector<double>{1,3},std::vector<double>{0,0},e,std::vector<double>{4,0},1);
 TOXAL_REQUIRE(r.status==PassiveGraphStatus::Converged&&r.field.size()==2);
 TOXAL_REQUIRE(std::abs(r.field[0]-(1+3*std::exp(-8./3)))<=r.truncation_bound+1e-14);
 TOXAL_REQUIRE(std::abs(r.weighted_energy_final-4)<=4*r.truncation_bound+1e-14);
}
TOXAL_TEST(passive_uniformization_budget_and_invalid){
 std::vector<PassiveGraphLink> e{{0,1,2}};std::vector<double> c{1,3},s{0,0},x{4,0};PassiveGraphOptions o;
 o.maximum_slices=1;auto r=propagate_passive_graph(c,s,e,x,1000,o);
 TOXAL_REQUIRE(r.status==PassiveGraphStatus::SliceBudget&&r.field.empty());
 o.maximum_terms_per_slice=1; r=propagate_passive_graph(c,s,e,x,1,o);TOXAL_REQUIRE(r.status==PassiveGraphStatus::TermBudget&&r.field.empty());
 o.maximum_terms_per_slice=256;o.maximum_operator_work=1;r=propagate_passive_graph(c,s,e,x,1,o);TOXAL_REQUIRE(r.status==PassiveGraphStatus::WorkBudget&&r.field.empty());
 e.push_back({1,0,2});bool bad=false;try{(void)propagate_passive_graph(c,s,e,x,1);}catch(const std::invalid_argument&){bad=true;}TOXAL_REQUIRE(bad);
}
TOXAL_TEST(passive_uniformization_zero_time_and_graph){
 std::vector<double> c{1,2},s{0,0},x{-1,2};auto r=propagate_passive_graph(c,s,{},x,10);
 TOXAL_REQUIRE(r.status==PassiveGraphStatus::Converged&&r.field==x&&r.truncation_bound==0);
}
TOXAL_TEST(passive_uniformization_common_scale_invariance){
 std::vector<double> c{1,2},s{.25,0},x{3,1};std::vector<PassiveGraphLink> links{{0,1,.5}};
 auto ref=propagate_passive_graph(c,s,links,x,10);
 for(int k:{-500,500}){auto a=c,b=s;auto e=links;for(auto& t:a)t=std::ldexp(t,k);for(auto&t:b)t=std::ldexp(t,k);e[0].conductance=std::ldexp(e[0].conductance,k);
 auto r=propagate_passive_graph(a,b,e,x,10);TOXAL_REQUIRE(r.status==PassiveGraphStatus::Converged&&r.field==ref.field&&r.truncation_bound==ref.truncation_bound);}
}
