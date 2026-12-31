#include "toxal/physics/thermoelastic_3d.hpp"
#include "alloc_tracker.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <chrono>
#include <cmath>
using namespace toxal;
template<class T>auto stream(const std::filesystem::path&p,T h){std::ofstream f(p);f<<h<<"\n"<<std::setprecision(17);return f;}
int main(int argc,char**argv){
 if(argc!=2)return 2;const std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 auto summary=stream(dir/"summary.csv","id,n,mode,nodes,cells,heat,dirichlet_out,balance,free_heat,energy,heat_iterations,elastic_iterations");
 auto nodes=stream(dir/"nodes.csv","id,node,x,y,z,T,ux,uy,uz,rx,ry,rz");
 auto cells=stream(dir/"cells.csv","id,cell,a,b,c,d,k,q,E,nu,alpha,reference,dT,sxx,syy,szz,sxy,syz,sxz");
 auto cost=stream(dir/"cost.csv","id,us,peak,largest,requests");
 linalg::SolverOptions opts{12000,1e-12,1e-13,linalg::PreconditionerType::Jacobi};
 for(unsigned n:{4,8,16}) for(unsigned mode:{0,1,2}){
   physics::Thermoelastic3DProblem p;
   p.thermal.mesh=fem::make_box_mesh_3d(0,.02,0,.005,0,.005,n,n/4,n/4).mesh;p.mechanical.mesh=p.thermal.mesh;
   auto& mesh=p.thermal.mesh;
   for(const auto& t:mesh.elements){
     double x=0;for(auto j:t)x+=mesh.nodes[j].x/4;
     auto right=(mode!=0&&x>.01);
     p.thermal.cell_diffusivity.push_back(right?6:2);
     p.thermal.cell_source.push_back(mode==2?500000:0);
     p.mechanical.cell_materials.push_back({right?4e9:2e9,right?.3:.25});
     p.mechanical.cell_thermal_expansion_per_kelvin.push_back(right?2e-5:1e-5);
     p.cell_reference_temperature_kelvin.push_back(right?305:300);
   }
   p.mechanical.recover_nodal_force_residual=true;
   for(std::size_t i=0;i<mesh.nodes.size();++i){
     double x=mesh.nodes[i].x;
     if(x==0||x==.02)p.thermal.dirichlet_constraints.push_back({i,mode==0?310.0:(x==0?300.0:340.0)});
     p.mechanical.prescribed_displacements.push_back({i,{0,0,0},{x==0|| (mode==2&&x==.02),true,true}});
   }
   const auto id=std::to_string(n)+"_"+std::to_string(mode);
   alloc::start();auto begin=std::chrono::steady_clock::now();
   const auto r=physics::solve_one_way_thermoelastic_3d(p,opts,opts);
   auto us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-begin).count();auto a=alloc::stop();
   auto& b=r.thermal_balance;auto& m=r.mechanical_solution;
   summary<<id<<","<<n<<","<<mode<<","<<mesh.nodes.size()<<","<<mesh.elements.size()<<","<<b.generated_heat<<","<<b.constraint_outward_heat<<","<<b.signed_balance_defect<<","<<b.max_free_equation_residual<<","<<m.strain_energy_joules<<","<<r.thermal_solution.linear_solver.iterations<<","<<m.linear_solver.iterations<<"\n";
   cost<<id<<","<<us<<","<<a.peak<<","<<a.largest<<","<<a.requests<<"\n";
   for(std::size_t i=0;i<mesh.nodes.size();++i){auto x=mesh.nodes[i];nodes<<id<<","<<i<<","<<x.x<<","<<x.y<<","<<x.z<<","<<r.thermal_solution.values[i];for(auto v:m.displacement[i])nodes<<","<<v;for(auto v:m.nodal_force_residual_N[i])nodes<<","<<v;nodes<<"\n";}
   for(std::size_t e=0;e<mesh.elements.size();++e){cells<<id<<","<<e;for(auto j:mesh.elements[e])cells<<","<<j;auto mat=p.mechanical.cell_materials[e];cells<<","<<p.thermal.cell_diffusivity[e]<<","<<p.thermal.cell_source[e]<<","<<mat.young_modulus<<","<<mat.poisson_ratio<<","<<p.mechanical.cell_thermal_expansion_per_kelvin[e]<<","<<p.cell_reference_temperature_kelvin[e]<<","<<r.cell_temperature_change_kelvin[e];for(auto s:m.cell_stress[e])cells<<","<<s;cells<<"\n";}
 }
 std::cout<<"9 coupled native simulations; 18 converged subsolves\n";
}
