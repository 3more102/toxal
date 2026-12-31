#include "adaptive_electrothermal_localized_fixture.hpp"
#include <iostream>
#include <stdexcept>
using namespace fixture;
void req(bool a,const char*m){if(!a)throw std::runtime_error(m);}
int main(){try{
 auto p=make(0);auto e=solver();
 auto old=physics::solve_adaptive_stationary_electrothermal_3d(p,opts(600,false),e,e);
 auto a=physics::solve_adaptive_stationary_electrothermal_3d(p,opts(600,true),e,e);
 req(old.stop_reason==physics::AdaptiveStationaryElectrothermalStop3D::MeshBudgetReached,"baseline budget stop");
 req(a.final_problem.electrical.mesh.elements.size()>old.final_problem.electrical.mesh.elements.size()&&a.final_problem.electrical.mesh.elements.size()<=600,"partial exact closure use");
 bool limited=false;
 for(auto c:a.cycles){
  if(c.refined&&c.budget_limited){limited=true;req(c.requested_elements>600&&c.proposed_elements<=600&&c.union_marked<c.requested_union_marked&&c.budget_probes>0,"full vs partial trace");
  req(c.accepted_electrical_bulk_fraction<=1+1e-12&&c.accepted_thermal_bulk_fraction<=1+1e-12,"actual partial fractions");
  req(c.max_relative_parent_volume_defect<1e-12&&c.electrical_cell_source_transfer_relative_defect<1e-12&&c.thermal_base_cell_source_transfer_relative_defect<1e-12,"conservative partial transfer");}
 }
 req(limited&&!a.joint_tolerance_satisfied,"no tolerance from subset");
 auto b=physics::solve_adaptive_stationary_electrothermal_3d(p,opts(600,true),e,e);
 req(a.final_solution.electrical_solution.values==b.final_solution.electrical_solution.values&&a.last_transfer->marked_elements==b.last_transfer->marked_elements,"deterministic repeat");
 auto cap=opts(p.electrical.mesh.elements.size(),true);cap.maximum_budget_probes=1;
 auto z=physics::solve_adaptive_stationary_electrothermal_3d(p,cap,e,e);
 req(z.stop_reason==physics::AdaptiveStationaryElectrothermalStop3D::BudgetSearchLimit&&!z.last_transfer&&!z.joint_tolerance_satisfied,"bounded search no accepted subset");
 cap.maximum_budget_probes=0;bool bad=false;try{(void)physics::solve_adaptive_stationary_electrothermal_3d(p,cap,e,e);}catch(const std::invalid_argument&){bad=true;}req(bad,"invalid probe cap");
 std::cout<<"Native localized partial budget, exact closure, source conservation, bounded stop and deterministic controls passed\n";
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
