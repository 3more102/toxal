#include "toxal/physics/cartesian_tetra_heat_3d.hpp"
#include "toxal/physics/linear_elasticity_3d.hpp"
#include "toxal/physics/thermoelastic_3d.hpp"
#include "toxal/fem/energy_balance_3d.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
using namespace toxal;
namespace fs=std::filesystem;
int main(int argc,char**argv){
 if(argc!=2)return 2;
 fs::path out=argv[1]; fs::create_directories(out);
 std::ofstream cases(out/"cross.csv"),nodes(out/"cross-nodes.csv"),cells(out/"cross-cells.csv");
 for(auto*f:{&cases,&nodes,&cells}) *f<<std::setprecision(17);
 cases<<"id,N,scenario,mode,nodes,tets,fixed,source,generated,wall,balance,free_residual,iterations,elastic_energy\n";
 nodes<<"id,node,x,y,z,fixed,dirichlet,load,T,ux,uy,uz\n";
 cells<<"id,cell,a,b,c,d,q_map,deltaT,sxx,syy,szz,sxy,syz,sxz\n";
 const linalg::SolverOptions opts{4000,1e-11,1e-22,linalg::PreconditionerType::IncompleteCholesky0};
 unsigned id=0;
 for(unsigned N:{2u,4u,8u})for(unsigned scenario:{0u,1u,2u})for(unsigned mode:{0u,1u}){
  ++id;
  auto box=fem::make_box_mesh_3d(0,1,0,1,0,1,N,N,N);
  const fvm::CartesianCellFaces3D faces{{{0.,.23,.61,1.},{0.,.19,.73,1.},{0.,.17,.58,1.}}};
  std::vector<double> heat(27);
  for(unsigned k=0;k<3;++k)for(unsigned j=0;j<3;++j)for(unsigned i=0;i<3;++i) heat[i+3*(j+3*k)]=10+3*i+5*j+7*k;
  const auto mapped=physics::project_cartesian_tetra_heat_3d(faces,heat,box.mesh);
  fem::ScalarDiffusion3DProblem p;p.mesh=box.mesh;p.diffusivity=[](double,double,double){return 1.7;};
  // Deliberately add a uniform source to test additive, not double-counted,
  // loading. Nonzero prescribed values test lifting; all-fixed tests the
  // zero free-DOF fallback and full source reaction bookkeeping.
  p.source=[](double,double,double){return 2.;};
  std::vector<bool> fixed(box.mesh.nodes.size());
  for(std::size_t i=0;i<box.mesh.nodes.size();++i){
   auto v=box.mesh.nodes[i];
   if(scenario==2 || v.z==0 || v.z==1 || (scenario==1 && v.x==0)){
    fixed[i]=true;p.dirichlet_constraints.push_back({i,300.+5*v.z+3*v.x});
   }
  }
  std::vector<double> applied_load=mapped.nodal_load_W;
  if(mode==1)p.cell_source=mapped.cell_density_W_m3;
  auto sol=mode==0?fem::solve_scalar_diffusion_3d_with_assembled_load(p,mapped.nodal_load_W,opts):fem::solve_scalar_diffusion_3d(p,opts);
  if(!sol.linear_solver.converged)throw std::runtime_error("thermal solve did not converge");
  auto balance=mode==0?fem::evaluate_diffusion_energy_balance_3d_with_assembled_load(p,sol.values,mapped.nodal_load_W):fem::evaluate_diffusion_energy_balance_3d(p,sol.values);
  physics::LinearElasticity3DProblem elastic;elastic.mesh=box.mesh;
  elastic.cell_materials.assign(box.mesh.elements.size(),{1000.,.25});
  elastic.cell_thermal_expansion_per_kelvin.assign(box.mesh.elements.size(),.001);
  for(auto c:box.mesh.elements){
   const double dt=(sol.values[c[0]]+sol.values[c[1]]+sol.values[c[2]]+sol.values[c[3]])/4-300.;
   elastic.cell_temperature_change_kelvin.push_back(dt);
  }
  for(std::size_t i=0;i<box.mesh.nodes.size();++i)elastic.prescribed_displacements.push_back({i,{0.,0.,0.}});
  auto el=physics::solve_linear_elasticity_3d(elastic,opts);
  if(mode==1){
   // T18 wrapper currently accepts cell density but not exact assembled
   // nodal source. Compare actual wrapper against explicitly staged path.
   physics::Thermoelastic3DProblem coupled;
   coupled.thermal=p;coupled.mechanical=elastic;
   coupled.mechanical.cell_temperature_change_kelvin.clear();
   coupled.cell_reference_temperature_kelvin.assign(box.mesh.elements.size(),300.);
   const auto c=physics::solve_one_way_thermoelastic_3d(coupled,opts,opts);
   if(c.thermal_solution.values!=sol.values || c.mechanical_solution.displacement!=el.displacement ||
      std::abs(c.mechanical_solution.strain_energy_joules-el.strain_energy_joules)>2e-13)
      throw std::runtime_error("T18 wrapper does not match explicitly staged coupling");
   // Export density separately; independent oracle assembles it from
   // tetra volumes, NOT from the consistent nodal map.
   applied_load.assign(box.mesh.nodes.size(),0.);
  }
  if(!el.linear_solver.converged)throw std::runtime_error("fully clamped elasticity did not converge");
  cases<<id<<','<<N<<','<<scenario<<','<<mode<<','<<box.mesh.nodes.size()<<','<<box.mesh.elements.size()<<','<<p.dirichlet_constraints.size()<<','<<mapped.source_power_W<<','<<balance.generated_heat<<','<<balance.constraint_outward_heat<<','<<balance.signed_balance_defect<<','<<balance.max_free_equation_residual<<','<<sol.linear_solver.iterations<<','<<el.strain_energy_joules<<'\n';
  for(std::size_t i=0;i<box.mesh.nodes.size();++i){auto v=box.mesh.nodes[i];auto u=el.displacement[i];nodes<<id<<','<<i<<','<<v.x<<','<<v.y<<','<<v.z<<','<<fixed[i]<<','<<300.+5*v.z+3*v.x<<','<<applied_load[i]<<','<<sol.values[i]<<','<<u[0]<<','<<u[1]<<','<<u[2]<<'\n';}
  for(std::size_t i=0;i<box.mesh.elements.size();++i){auto c=box.mesh.elements[i];cells<<id<<','<<i<<','<<c[0]<<','<<c[1]<<','<<c[2]<<','<<c[3]<<','<<mapped.cell_density_W_m3[i]<<','<<elastic.cell_temperature_change_kelvin[i];for(double s:el.cell_stress[i])cells<<','<<s;cells<<'\n';}
 }
}
