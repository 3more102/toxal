#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_interval_identification.hpp"
#include <cmath>
using namespace toxal::linalg;
TOXAL_TEST(interval_id_scalar_noisy_bounds){
 auto r=contract_passive_graph_parameters(1,{},std::vector<std::size_t>{0},
  std::vector<GraphBoundedObservation>{{{2},{{2,4}}}},std::vector<GraphBoxInterval>{{0,10}});
 TOXAL_REQUIRE(r.status==IntervalIdentificationStatus::Enclosure&&r.parameters[0].low<=1&&r.parameters[0].low>.99999);
 TOXAL_REQUIRE(r.parameters[0].high>=2&&r.parameters[0].high<2.00001&&r.feasible_midpoint.size()==1&&!r.proof.empty());
}
TOXAL_TEST(interval_id_parallel_ambiguity_retained){
 auto r=contract_passive_graph_parameters(2,std::vector<IdentificationEdge>{{0,1},{1,0}},{},
  std::vector<GraphBoundedObservation>{{{2,1},{{3,3},{-3,-3}}}},std::vector<GraphBoxInterval>{{0,10},{0,10}});
 TOXAL_REQUIRE(r.status==IntervalIdentificationStatus::Enclosure&&r.parameters.size()==2);
 for(auto x:r.parameters)TOXAL_REQUIRE(x.low==0&&x.high>=3&&x.high<3.00001);
}
TOXAL_TEST(interval_id_inconsistency_proof){
 auto r=contract_passive_graph_parameters(1,{},std::vector<std::size_t>{0},
  std::vector<GraphBoundedObservation>{{{1},{{1,1}}},{{1},{{2,2}}}},std::vector<GraphBoxInterval>{{0,10}});
 TOXAL_REQUIRE(r.status==IntervalIdentificationStatus::Infeasible&&r.parameters.empty()&&r.infeasible_row==1&&!r.proof.empty());
}
TOXAL_TEST(interval_id_exact_hidden_defect){
 auto r=contract_passive_graph_parameters(2,std::vector<IdentificationEdge>{{0,1}},std::vector<std::size_t>{0},
  std::vector<GraphBoundedObservation>{{{1,2},{{1,1},{0,1}}}},std::vector<GraphBoxInterval>{{0x1p-100,0x1p-100},{1,1}});
 TOXAL_REQUIRE(r.status==IntervalIdentificationStatus::Infeasible&&r.infeasible_row==0&&r.proof.empty());
}
TOXAL_TEST(interval_id_budget_and_nonbinary_feasible_point){
 IntervalIdentificationOptions o;o.maximum_cuts=0;auto r=contract_passive_graph_parameters(1,{},std::vector<std::size_t>{0},
  std::vector<GraphBoundedObservation>{{{2},{{2,4}}}},std::vector<GraphBoxInterval>{{0,10}},o);
 TOXAL_REQUIRE(r.status==IntervalIdentificationStatus::BudgetLimited&&r.parameters[0].low==0&&r.parameters[0].high==10);
 r=contract_passive_graph_parameters(1,{},std::vector<std::size_t>{0},
  std::vector<GraphBoundedObservation>{{{3},{{1,1}}}},std::vector<GraphBoxInterval>{{0,1}});
 TOXAL_REQUIRE(r.status==IntervalIdentificationStatus::Enclosure&&r.parameters[0].low<=1./3&&r.parameters[0].high>=1./3&&r.feasible_midpoint.empty());
}
