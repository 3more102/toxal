#include "test_framework.hpp"
#include "toxal/linalg/scheduled_driven_graph.hpp"
#include <cmath>
#include <stdexcept>
using namespace toxal::linalg;
namespace {DrivenGraphSegment seg(double c,double sink,double src,double t){return {{c},{sink},{src},{},t};}}
TOXAL_TEST(scheduled_graph_conserves_enthalpy_on_capacity_jump){
 std::vector<DrivenGraphSegment> a{seg(2,0,0,1),seg(4,0,0,0),seg(1,0,0,0)};
 auto r=propagate_driven_graph_schedule(a,std::vector<double>{8});TOXAL_REQUIRE(r.status==DrivenGraphScheduleStatus::Converged);
 TOXAL_REQUIRE(r.field==std::vector<double>{16}&&r.initial_energy==16&&r.final_energy==16&&r.capacity_jump_defect==0&&r.balance_defect==0);
}
TOXAL_TEST(scheduled_graph_piecewise_exact_single_sink){
 std::vector<DrivenGraphSegment> a{seg(2,1,3,2),seg(4,2,-1,1),seg(1,1,0,4)};
 double y=5,z=0;double old_c=a[0].capacities[0];
 for(const auto& s:a){double c=s.capacities[0],b=s.sink[0],p=s.source_power[0];y*=old_c/c;double next=p/b+(y-p/b)*std::exp(-b*s.duration/c);z+=p*s.duration+c*(y-next);y=next;old_c=c;}
 auto r=propagate_driven_graph_schedule(a,std::vector<double>{5});
 TOXAL_REQUIRE(r.status==DrivenGraphScheduleStatus::Converged);
 TOXAL_REQUIRE(std::abs(r.field[0]-y)<=r.temperature_truncation_estimate+1e-13);
 TOXAL_REQUIRE(std::abs(r.sink_energy-z)<=r.sink_energy_truncation_estimate+1e-12);
}
TOXAL_TEST(scheduled_graph_segment_split_covariance){
 DrivenGraphSegment s{{1,2},{.25,.5},{1,-.2},{{0,1,.5}},4};
 auto a=propagate_driven_graph_schedule(std::vector<DrivenGraphSegment>{s},std::vector<double>{4,-1});s.duration=2;
 auto b=propagate_driven_graph_schedule(std::vector<DrivenGraphSegment>{s,s},std::vector<double>{4,-1});
 TOXAL_REQUIRE(a.status==DrivenGraphScheduleStatus::Converged&&b.status==DrivenGraphScheduleStatus::Converged);
 for(int i=0;i<2;++i)TOXAL_REQUIRE(std::abs(a.field[i]-b.field[i])<=a.temperature_truncation_estimate+b.temperature_truncation_estimate+1e-13);
 TOXAL_REQUIRE(std::abs(a.sink_energy-b.sink_energy)<=a.sink_energy_truncation_estimate+b.sink_energy_truncation_estimate+1e-12);
}
TOXAL_TEST(scheduled_graph_global_budgets_fail_closed){
 std::vector<DrivenGraphSegment> a{seg(2,1,3,2),seg(2,1,3,2)};DrivenGraphScheduleOptions o;
 o.maximum_segments=1;auto r=propagate_driven_graph_schedule(a,std::vector<double>{8},o);TOXAL_REQUIRE(r.status==DrivenGraphScheduleStatus::SegmentBudget&&r.field.empty()&&r.ledger.empty());
 o.maximum_segments=2;o.maximum_total_slices=1;r=propagate_driven_graph_schedule(a,std::vector<double>{8},o);TOXAL_REQUIRE(r.status==DrivenGraphScheduleStatus::SliceBudget&&r.completed_segments==1&&r.field.empty()&&r.ledger.empty());
 o.maximum_total_slices=20;o.maximum_temperature_truncation_estimate=0;r=propagate_driven_graph_schedule(a,std::vector<double>{8},o);TOXAL_REQUIRE(r.status==DrivenGraphScheduleStatus::EstimateBudget&&r.field.empty());
}
TOXAL_TEST(scheduled_graph_rejects_invalid_capacity){
 std::vector<DrivenGraphSegment> a{seg(2,1,3,2),seg(0,1,3,2)};bool bad=false;try{(void)propagate_driven_graph_schedule(a,std::vector<double>{8});}catch(const std::invalid_argument&){bad=true;}TOXAL_REQUIRE(bad);
}
