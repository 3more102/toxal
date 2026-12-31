#include "toxal/physics/electrothermal_3d.hpp"
#include <algorithm>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
using namespace toxal::fem;
using namespace toxal::physics;
int main(int argc,char**argv) {
 if(argc!=2) return 2;
 std::ofstream cases(std::string(argv[1])+"/cases.csv"), nodes(std::string(argv[1])+"/nodes.csv"), cells(std::string(argv[1])+"/cells.csv");
 if(!cases||!nodes||!cells) return 3;
 cases<<std::setprecision(17); nodes<<std::setprecision(17); cells<<std::setprecision(17);
 cases<<"id,n,v,ratio,seed,nodes,cells,joule,heat,balance,e_iter,t_iter\n";
 nodes<<"id,index,x,y,z,V,T,thermal_index\n";
 cells<<"id,index,n0,n1,n2,n3,sigma,k,base,joule,thermal_index,mapped,combined\n";
 std::size_t id=0;
 for (int n:{2,4,8,16}) for (double v:{0.,1.,4.}) for(double ratio:{.25,4.}) for(unsigned seed:{0u,47u,913u}) {
  auto box=make_box_mesh_3d(0,1,0,.5,0,.5,n,n/2,n/2);
  Electrothermal3DProblem p; p.electrical.mesh=box.mesh;
  p.thermal.mesh=box.mesh;
  for(const auto& e:box.mesh.elements) {
   double x=0; for(auto j:e)x+=box.mesh.nodes[j].x/4;
   bool left=x<.5;
   p.electrical.cell_diffusivity.push_back(left?1.:ratio);
   p.thermal.cell_diffusivity.push_back(left?1.5:4.);
   p.thermal.cell_source.push_back(left?.1:.3);
  }
  for(size_t j=0;j<box.mesh.nodes.size();++j) {
   const auto x=box.mesh.nodes[j].x;
   if(x==0 || x==1) {
    p.electrical.dirichlet_constraints.push_back({j,v*x});
    p.thermal.dirichlet_constraints.push_back({j,300.});
   }
  }
  auto& t=p.thermal; std::mt19937 rng(seed);
  std::vector<size_t> nm(t.mesh.nodes.size()),cm(t.mesh.elements.size());
  std::iota(nm.begin(),nm.end(),0);std::iota(cm.begin(),cm.end(),0);
  if(seed) {std::shuffle(nm.begin(),nm.end(),rng); std::shuffle(cm.begin(),cm.end(),rng);}
  auto old=t;
  for(size_t j=0;j<nm.size();++j)t.mesh.nodes[nm[j]]=old.mesh.nodes[j];
  for(auto& c:t.dirichlet_constraints)c.node=nm[c.node];
  for(size_t j=0;j<cm.size();++j) {
   auto e=old.mesh.elements[j]; for(auto& i:e)i=nm[i];
   if(seed) std::shuffle(e.begin(),e.end(),rng);
   t.mesh.elements[cm[j]]=e;
   t.cell_diffusivity[cm[j]]=old.cell_diffusivity[j];
   t.cell_source[cm[j]]=old.cell_source[j];
  }
  toxal::linalg::SolverOptions opts;opts.max_iterations=20000;opts.relative_tolerance=1e-12;opts.absolute_tolerance=0;opts.preconditioner=toxal::linalg::PreconditionerType::Jacobi;
  auto r=solve_one_way_electrothermal_3d(p,opts,opts,ElectrothermalMeshMatch3D::ExactReordered);
  cases<<id<<','<<n<<','<<v<<','<<ratio<<','<<seed<<','<<nm.size()<<','<<cm.size()<<','<<r.total_joule_power_watts<<','<<r.thermal_balance.generated_heat<<','<<r.thermal_balance.signed_balance_defect<<','<<r.electrical_solution.linear_solver.iterations<<','<<r.thermal_solution.linear_solver.iterations<<'\n';
  for(size_t j=0;j<nm.size();++j) {
   auto a=box.mesh.nodes[j];
   nodes<<id<<','<<j<<','<<a.x<<','<<a.y<<','<<a.z<<','<<r.electrical_solution.values[j]<<','<<r.thermal_solution.values[nm[j]]<<','<<nm[j]<<'\n';
  }
  for(size_t j=0;j<cm.size();++j) {
   auto e=box.mesh.elements[j];
   cells<<id<<','<<j;for(auto k:e)cells<<','<<k;
   cells<<','<<p.electrical.cell_diffusivity[j]<<','<<old.cell_diffusivity[j]<<','<<old.cell_source[j]<<','<<r.joule_density[j]<<','<<cm[j]<<','<<r.thermal_to_electrical_cell[cm[j]]<<','<<r.heated_thermal_problem.cell_source[cm[j]]<<'\n';
  }
  ++id;
 }
 std::cout<<"native coupled solves "<<id<<'\n';
}
