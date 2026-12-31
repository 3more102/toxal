#include "fixture.hpp"
#include <iostream>
#include <iomanip>
#include <chrono>
using namespace toxal::physics;
int main(int argc,char**){
 std::cout<<std::setprecision(17);
 int id=0;
 auto run=[&](int n,int kind,int max,size_t budget=100000){
  auto p=fixture::make(n);auto solver=fixture::solver();
  AdaptiveStationaryElectrothermalOptions3D o;o.maximum_refinements=max;o.maximum_elements=budget;
  o.electrical.relative_tolerance=.4;o.thermal.relative_tolerance=.4;
  o.electrical.scaling=toxal::fem::DiffusionResidualScaling3D::CellwiseScalarEnergy;o.thermal.scaling=o.electrical.scaling;
  if(kind==1)o.thermal.absolute_tolerance=1e30;
  if(kind==2)o.electrical.absolute_tolerance=1e30;
  if(kind==3){o.electrical.absolute_tolerance=6.;o.thermal.absolute_tolerance=100.;}
  auto start=std::chrono::steady_clock::now();auto r=solve_adaptive_stationary_electrothermal_3d(p,o,solver,solver);
  double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  auto& m=r.final_problem.electrical.mesh;
  if(argc>1){std::cout<<id++<<","<<m.nodes.size()<<","<<m.elements.size()<<","<<r.cycles.size()<<","<<seconds<<"\n";return;}
  std::cout<<"R,"<<id<<","<<n<<","<<kind<<","<<max<<","<<budget<<","<<m.nodes.size()<<","<<m.elements.size()<<","<<r.joint_tolerance_satisfied<<","<<static_cast<int>(r.stop_reason)<<","<<r.electrical_target_indicator<<","<<r.thermal_target_indicator<<","<<r.final_solution.total_joule_power_watts<<","<<r.final_solution.thermal_balance.generated_heat<<","<<r.final_solution.thermal_balance.signed_balance_defect<<"\n";
  for(size_t i=0;i<r.cycles.size();i++){auto c=r.cycles[i];std::cout<<"C,"<<id<<","<<i<<","<<c.nodes<<","<<c.elements<<","<<c.electrical_indicator<<","<<c.thermal_indicator<<","<<c.electrical_indicator_over_target<<","<<c.thermal_indicator_over_target<<","<<c.electrical_marked<<","<<c.thermal_marked<<","<<c.union_marked<<","<<c.electrical_bulk_fraction<<","<<c.thermal_bulk_fraction<<","<<c.proposed_nodes<<","<<c.proposed_elements<<","<<c.refined<<","<<c.max_relative_parent_volume_defect<<","<<c.electrical_cell_source_transfer_relative_defect<<","<<c.thermal_base_cell_source_transfer_relative_defect<<","<<c.coarse_joule_transfer_relative_defect<<","<<c.joule_power_watts<<","<<c.electrical_current_balance_defect_A<<","<<c.thermal_energy_balance_defect_W<<"\n";}
  for(size_t i=0;i<m.nodes.size();i++){auto x=m.nodes[i];std::cout<<"N,"<<id<<","<<i<<","<<x.x<<","<<x.y<<","<<x.z<<","<<r.final_solution.electrical_solution.values[i]<<","<<r.final_solution.thermal_solution.values[i]<<"\n";}
  for(size_t i=0;i<m.elements.size();i++){std::cout<<"T,"<<id<<","<<i;for(auto j:m.elements[i])std::cout<<","<<j;std::cout<<","<<r.final_solution.joule_density[i]<<","<<r.final_problem.electrical.cell_source[i]<<","<<r.final_problem.thermal.cell_source[i]<<","<<r.final_solution.heated_thermal_problem.cell_source[i]<<"\n";}
  for(size_t i=0;i<m.elements.size();i++)std::cout<<"H,"<<id<<","<<i<<","<<r.electrical_indicators.element_errors[i]<<","<<r.thermal_indicators.element_errors[i]<<"\n";
  if(r.last_transfer){auto& a=*r.last_transfer;
   std::cout<<"A,"<<id<<","<<a.coarse_nodes<<","<<a.coarse_elements<<"\n";
   for(size_t i=0;i<a.parent_elements.size();i++)std::cout<<"P,"<<id<<","<<i<<","<<a.parent_elements[i]<<"\n";
   for(size_t i=0;i<a.midpoint_parent_edges.size();i++)std::cout<<"E,"<<id<<","<<i<<","<<a.midpoint_parent_edges[i][0]<<","<<a.midpoint_parent_edges[i][1]<<"\n";
   for(size_t i=0;i<a.transferred_electrical_values.size();i++)std::cout<<"F,"<<id<<","<<i<<","<<a.transferred_electrical_values[i]<<","<<a.transferred_thermal_values[i]<<"\n";
   for(size_t i=0;i<a.marked_elements.size();i++)std::cout<<"M,"<<id<<","<<a.marked_elements[i]<<"\n";
  }
  id++;
 };
 run(2,0,0);run(2,0,1);run(2,0,2);run(2,0,3);
 run(2,1,2);run(2,2,2);run(2,3,2);run(2,0,3,48);
 run(4,0,0);run(8,0,0);run(2,0,3,1023);
}
