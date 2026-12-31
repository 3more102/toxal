#include "adaptive_stationary_electrothermal_fixture.hpp"
#include <iostream>
#include <stdexcept>
#include <cmath>
using namespace toxal::physics;
void req(bool b,const char*m){if(!b)throw std::runtime_error(m);}
AdaptiveStationaryElectrothermalOptions3D opts(size_t max){
 AdaptiveStationaryElectrothermalOptions3D o;o.maximum_refinements=max;o.electrical.relative_tolerance=.4;o.thermal.relative_tolerance=.4;
 o.electrical.scaling=toxal::fem::DiffusionResidualScaling3D::CellwiseScalarEnergy;o.thermal.scaling=o.electrical.scaling;return o;
}
int main(){try{
 auto p=fixture::make(2);auto solver=fixture::solver();
 auto old=solve_one_way_electrothermal_3d(p,solver,solver);
 auto one=solve_adaptive_stationary_electrothermal_3d(p,opts(1),solver,solver);
 req(one.cycles.size()==2&&one.cycles[0].refined&&one.last_transfer,"one accepted common mesh");
 auto& c=one.cycles[0];req(c.electrical_marked>0&&c.thermal_marked>0&&c.union_marked<=c.electrical_marked+c.thermal_marked,"independent union");
 req(c.electrical_bulk_fraction>=.5&&c.thermal_bulk_fraction>=.5,"each field bulk");
 req(c.max_relative_parent_volume_defect<1e-12&&c.electrical_cell_source_transfer_relative_defect<1e-12&&c.thermal_base_cell_source_transfer_relative_defect<1e-12&&c.coarse_joule_transfer_relative_defect<1e-12,"actual transfer conservation");
 auto& r=*one.last_transfer;req(r.coarse_nodes==p.electrical.mesh.nodes.size(),"coarse provenance");
 for(size_t j=0;j<r.midpoint_parent_edges.size();j++){auto e=r.midpoint_parent_edges[j];size_t i=r.coarse_nodes+j;
 req(std::abs(r.transferred_electrical_values[i]-(old.electrical_solution.values[e[0]]+old.electrical_solution.values[e[1]])/2)<1e-14,"electric midpoint");
 req(std::abs(r.transferred_thermal_values[i]-(old.thermal_solution.values[e[0]]+old.thermal_solution.values[e[1]])/2)<1e-12,"thermal midpoint");}
 for(size_t j=0;j<one.final_problem.thermal.cell_source.size();j++){
  req(one.final_problem.thermal.cell_source[j]==4.,"base thermal source not stale heated source");
  req(std::abs(one.final_solution.heated_thermal_problem.cell_source[j]-4.-one.final_solution.joule_density[j])<1e-12,"fresh Joule once");
 }
 auto counts=toxal::fem::measure_adaptive_refinement_3d(p.electrical.mesh,r.marked_elements);
 req(counts.nodes==one.final_problem.electrical.mesh.nodes.size()&&counts.elements==one.final_problem.electrical.mesh.elements.size(),"exact preflight");
 auto no=opts(2);no.maximum_nodes=p.electrical.mesh.nodes.size();no.maximum_elements=p.electrical.mesh.elements.size();
 auto stop=solve_adaptive_stationary_electrothermal_3d(p,no,solver,solver);
 req(stop.stop_reason==AdaptiveStationaryElectrothermalStop3D::MeshBudgetReached&&!stop.last_transfer&&stop.final_problem.electrical.mesh.nodes.size()==p.electrical.mesh.nodes.size(),"budget preflight no refinement");
 auto tol=opts(2);tol.electrical.absolute_tolerance=6.;tol.thermal.absolute_tolerance=100.;
 auto pass=solve_adaptive_stationary_electrothermal_3d(p,tol,solver,solver);
 req(pass.joint_tolerance_satisfied&&pass.cycles.front().electrical_marked==0&&pass.cycles.front().thermal_marked>0,"both tolerances gate");
 auto zero=p;zero.electrical.source={};zero.thermal.source={};std::fill(zero.electrical.cell_source.begin(),zero.electrical.cell_source.end(),0);std::fill(zero.thermal.cell_source.begin(),zero.thermal.cell_source.end(),0);
 for(auto& f:zero.electrical.dirichlet_faces)f.value=[](double,double,double){return 0.;};
 for(auto& f:zero.thermal.dirichlet_faces)f.value=[](double,double,double){return 300.;};
 auto z=solve_adaptive_stationary_electrothermal_3d(zero,opts(2),solver,solver);req(z.joint_tolerance_satisfied&&z.cycles.size()==1&&!z.last_transfer,"zero indicators no repeated solve");
 bool bad=false;try{auto q=p;q.thermal.mesh.nodes[0].x+=.01;(void)solve_adaptive_stationary_electrothermal_3d(q,opts(1),solver,solver);}catch(const std::invalid_argument&){bad=true;}req(bad,"different shared mesh");
 bad=false;try{std::vector<size_t> marks{0,0};(void)toxal::fem::measure_adaptive_refinement_3d(p.electrical.mesh,marks);}catch(const std::invalid_argument&){bad=true;}req(bad,"duplicate preflight marks");
 std::cout<<"native dual-field refinement, conservative transfer, budget and tolerance controls passed\n";
}catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}}
