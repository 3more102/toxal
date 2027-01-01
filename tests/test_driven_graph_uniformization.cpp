#include "test_framework.hpp"
#include "toxal/linalg/driven_graph_uniformization.hpp"
#include <cmath>
#include <stdexcept>
using namespace toxal::linalg;
TOXAL_TEST(driven_graph_single_sink_exact_and_balance){
 auto r=propagate_driven_passive_graph(std::vector<double>{2},std::vector<double>{3},{},std::vector<double>{8},std::vector<double>{6},4);
 TOXAL_REQUIRE(r.status==PassiveGraphStatus::Converged);
 double y=2+6*std::exp(-6.),z=24+2*(8-y);
 TOXAL_REQUIRE(std::abs(r.field[0]-y)<=r.temperature_truncation_estimate+1e-14);
 TOXAL_REQUIRE(std::abs(r.sink_energy-z)<=r.sink_energy_truncation_estimate+1e-13);
 TOXAL_REQUIRE(std::abs(r.balance_defect)<=2*r.temperature_truncation_estimate+r.sink_energy_truncation_estimate+1e-13);
}
TOXAL_TEST(driven_graph_isolate_affine){
 auto r=propagate_driven_passive_graph(std::vector<double>{2,1},std::vector<double>{0,0},{},std::vector<double>{8,2},std::vector<double>{6,-1},4);
 TOXAL_REQUIRE(r.status==PassiveGraphStatus::Converged&&r.field==std::vector<double>({20,-2}));
 TOXAL_REQUIRE(r.sink_energy==0&&r.balance_defect==0&&r.temperature_truncation_estimate==0);
}
TOXAL_TEST(driven_graph_equilibrium_signed){
 std::vector<double> c{2,1},s{1,2},x{-1,3},source{-3,8};std::vector<PassiveGraphLink> links{{0,1,.5}};
 auto r=propagate_driven_passive_graph(c,s,links,x,source,9);
 TOXAL_REQUIRE(r.status==PassiveGraphStatus::Converged);
 for(int i=0;i<2;++i)TOXAL_REQUIRE(std::abs(r.field[i]-x[i])<=r.temperature_truncation_estimate+1e-13);
 TOXAL_REQUIRE(std::abs(r.sink_energy-45)<=r.sink_energy_truncation_estimate+1e-13);
}
TOXAL_TEST(driven_graph_source_free_agrees_prior){
 std::vector<double> c{1,2},s{0,.25},x{4,-1},zero{0,0};std::vector<PassiveGraphLink> e{{0,1,2}};
 auto a=propagate_passive_graph(c,s,e,x,2);auto b=propagate_driven_passive_graph(c,s,e,x,zero,2);
 TOXAL_REQUIRE(a.status==PassiveGraphStatus::Converged&&b.status==PassiveGraphStatus::Converged);
 for(int i=0;i<2;++i)TOXAL_REQUIRE(std::abs(a.field[i]-b.field[i])<=a.truncation_bound+b.temperature_truncation_estimate+1e-13);
}
TOXAL_TEST(driven_graph_limits_and_validation){
 std::vector<double> c{1,2},s{0,.25},x{4,-1},source{1,2};std::vector<PassiveGraphLink> e{{0,1,2}};PassiveGraphOptions o;
 o.maximum_slices=1;auto a=propagate_driven_passive_graph(c,s,e,x,source,100,o);TOXAL_REQUIRE(a.status==PassiveGraphStatus::SliceBudget&&a.field.empty());
 o.maximum_terms_per_slice=1;a=propagate_driven_passive_graph(c,s,e,x,source,1,o);TOXAL_REQUIRE(a.status==PassiveGraphStatus::TermBudget&&a.field.empty());
 o.maximum_terms_per_slice=256;o.maximum_operator_work=1;a=propagate_driven_passive_graph(c,s,e,x,source,1,o);TOXAL_REQUIRE(a.status==PassiveGraphStatus::WorkBudget&&a.field.empty());
 bool invalid=false;try{(void)propagate_driven_passive_graph(c,s,e,x,std::vector<double>{1},1);}catch(const std::invalid_argument&){invalid=true;}TOXAL_REQUIRE(invalid);
}
