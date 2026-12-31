#include "fixture.hpp"
#include <iomanip>
#include <iostream>
#include <chrono>
using namespace fixture;
int main(int argc,char**){
 std::cout<<std::setprecision(17);int id=0;
 auto run=[&](int kind,int uniform,size_t cap,bool partial,size_t max){
  auto p=make(kind,uniform);auto start=std::chrono::steady_clock::now();
  auto r=physics::solve_adaptive_stationary_electrothermal_3d(p,opts(cap,partial,max),solver(),solver());
  double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  auto& m=r.final_problem.electrical.mesh;
  if(argc>1){std::cout<<id++<<','<<kind<<','<<uniform<<','<<cap<<','<<partial<<','<<max<<','<<m.nodes.size()<<','<<m.elements.size()<<','<<seconds<<'\n';return;}
  std::cout<<"R,"<<id<<','<<kind<<','<<uniform<<','<<cap<<','<<partial<<','<<max<<','<<m.nodes.size()<<','<<m.elements.size()<<','<<int(r.stop_reason)<<','<<r.joint_tolerance_satisfied<<','<<r.electrical_target_indicator<<','<<r.thermal_target_indicator<<','<<r.final_solution.total_joule_power_watts<<','<<r.final_solution.thermal_balance.generated_heat<<'\n';
  for(size_t i=0;i<r.cycles.size();i++){
   auto c=r.cycles[i];
   std::cout<<"C,"<<id<<','<<i<<','<<c.nodes<<','<<c.elements<<','<<c.electrical_indicator<<','<<c.thermal_indicator<<','<<c.electrical_marked<<','<<c.thermal_marked<<','<<c.union_marked<<','<<c.requested_union_marked<<','<<c.proposed_nodes<<','<<c.proposed_elements<<','<<c.requested_nodes<<','<<c.requested_elements<<','<<c.refined<<','<<c.budget_limited<<','<<c.budget_probes<<','<<c.budget_search_exhausted<<','<<c.accepted_electrical_bulk_fraction<<','<<c.accepted_thermal_bulk_fraction<<','<<c.max_relative_parent_volume_defect<<','<<c.electrical_cell_source_transfer_relative_defect<<','<<c.thermal_base_cell_source_transfer_relative_defect<<','<<c.coarse_joule_transfer_relative_defect<<'\n';
  }
  for(size_t i=0;i<m.nodes.size();i++){auto x=m.nodes[i];std::cout<<"N,"<<id<<','<<i<<','<<x.x<<','<<x.y<<','<<x.z<<','<<r.final_solution.electrical_solution.values[i]<<','<<r.final_solution.thermal_solution.values[i]<<'\n';}
  for(size_t i=0;i<m.elements.size();i++){
   std::cout<<"T,"<<id<<','<<i;for(auto j:m.elements[i])std::cout<<','<<j;
   std::cout<<','<<r.final_problem.electrical.cell_diffusivity[i]<<','<<r.final_problem.thermal.cell_diffusivity[i]<<','<<r.final_problem.electrical.cell_source[i]<<','<<r.final_problem.thermal.cell_source[i]<<','<<r.final_solution.joule_density[i]<<','<<r.final_solution.heated_thermal_problem.cell_source[i]<<'\n';
   std::cout<<"H,"<<id<<','<<i<<','<<r.electrical_indicators.element_errors[i]<<','<<r.thermal_indicators.element_errors[i]<<'\n';
  }
  if(r.last_transfer){auto& a=*r.last_transfer;
   std::cout<<"A,"<<id<<','<<a.coarse_nodes<<','<<a.coarse_elements<<'\n';
   for(size_t i=0;i<a.parent_elements.size();i++)std::cout<<"P,"<<id<<','<<i<<','<<a.parent_elements[i]<<'\n';
   for(auto m:a.marked_elements)std::cout<<"M,"<<id<<','<<m<<'\n';
  }
  ++id;
 };
 for(int kind:{0,1}){
  run(kind,1,100000,false,0);run(kind,2,100000,false,0);
  for(size_t cap:{size_t(600),size_t(1200),size_t(2000)}){
   run(kind,1,cap,false,4);
   for(size_t max:{size_t(1),size_t(2),size_t(4)})run(kind,1,cap,true,max);
  }
 }
}
