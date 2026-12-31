#include "toxal/physics/linear_elasticity_3d.hpp"
#include "alloc_tracker.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <chrono>
using namespace toxal;
template<class T>auto stream(const std::filesystem::path&p,T h){std::ofstream f(p);f<<h<<"\n"<<std::setprecision(17);return f;}
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 auto summary=stream(dir/"summary.csv","id,n,mode,nodes,cells,J,primal_iters,adjoint_iters,fd_cases");
 auto nodes=stream(dir/"nodes.csv","id,node,x,y,z,wx,wy,wz,ux,uy,uz,lx,ly,lz,fixx,fixy,fixz,px,py,pz");
 auto cells=stream(dir/"cells.csv","id,cell,a,b,c,d,E,nu,alpha,dt,da,dT");
 auto fd=stream(dir/"fd.csv","id,cell,param,step,derivative");
 auto cost=stream(dir/"cost.csv","id,adjoint_us,peak,requests,fd_us,fd_peak");
 linalg::SolverOptions opts{12000,1e-12,1e-13,linalg::PreconditionerType::Jacobi};
 std::size_t total=0;
 for(unsigned n:{4,8,16})for(unsigned mode:{0,1,2}){
  physics::LinearElasticity3DProblem p;
  p.mesh=fem::make_box_mesh_3d(0,1,0,.25,0,.25,n,n/4,n/4).mesh;
  auto& mesh=p.mesh;
  std::vector<physics::ElasticVector3D>w(mesh.nodes.size());
  std::size_t tips=0;for(auto x:mesh.nodes)if(x.x==1)++tips;
  for(std::size_t i=0;i<mesh.nodes.size();++i){
   auto x=mesh.nodes[i];
   if(x.x==1) w[i][0]=1./tips;
   if(mode==2 && x.x==0)w[i][0]=.2/tips;
   if(mode==2)w[i][1]=.01; // prescribed weights contribute zero sensitivity
   p.prescribed_displacements.push_back({i,{mode==2?.1:0,0,0},{x.x==0|| (mode==2&&x.x==1),true,true}});
   if(mode==2 && x.x>.4 && x.x<.6)w[i][0]=.1/mesh.nodes.size();
  }
  for(auto tet:mesh.elements){
   double x=0;for(auto j:tet)x+=mesh.nodes[j].x/4;
   bool b=mode!=0&&x>.5;
   p.cell_materials.push_back({b?2400.:1200.,b?.3:.25});
   p.cell_thermal_expansion_per_kelvin.push_back(b?-.001:.002);
   p.cell_temperature_change_kelvin.push_back(mode==0?5:(2+6*x));
  }
  auto id=std::to_string(n)+"_"+std::to_string(mode);
  auto begin=std::chrono::steady_clock::now();
  auto objective=[&](auto& z){auto f=physics::solve_linear_elasticity_3d(z,opts);if(!f.linear_solver.converged)throw std::runtime_error("FD nonconvergence");long double J=0;for(std::size_t i=0;i<w.size();++i)for(int j=0;j<3;++j)J+=static_cast<long double>(w[i][j])*f.displacement[i][j];return static_cast<double>(J);};
  auto count=mesh.elements.size();std::size_t tested=0;
  alloc::start();begin=std::chrono::steady_clock::now();
  for(std::size_t e=0;e<count;++e)if(n==4|| e%((count+11)/12)==0)for(int param=0;param<2;++param){
   auto z=p;auto& arr=param==0?z.cell_temperature_change_kelvin:z.cell_thermal_expansion_per_kelvin;auto v=arr[e];double h=param==0?.01:1e-5;arr[e]=v+h;double plus=objective(z);arr[e]=v-h;double minus=objective(z);fd<<id<<","<<e<<","<<param<<","<<h<<","<<(plus-minus)/(2*h)<<"\n";++tested;
  }
  auto fdus=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-begin).count();auto ac=alloc::stop();
  alloc::start();begin=std::chrono::steady_clock::now();
  auto r=physics::solve_elastic_thermal_sensitivity_3d(p,w,opts);
  auto us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-begin).count();auto a=alloc::stop();
  auto ordinary=physics::solve_linear_elasticity_3d(p,opts);
  if(ordinary.displacement!=r.forward.displacement)throw std::runtime_error("legacy mismatch");
  cost<<id<<","<<us<<","<<a.peak<<","<<a.requests<<","<<fdus<<","<<ac.peak<<"\n";
  total+=tested;
  summary<<id<<","<<n<<","<<mode<<","<<mesh.nodes.size()<<","<<count<<","<<r.objective<<","<<r.forward.linear_solver.iterations<<","<<r.adjoint.iterations<<","<<tested<<"\n";
  for(std::size_t i=0;i<mesh.nodes.size();++i){auto x=mesh.nodes[i];nodes<<id<<","<<i<<","<<x.x<<","<<x.y<<","<<x.z;for(double v:w[i])nodes<<","<<v;for(double v:r.forward.displacement[i])nodes<<","<<v;for(int j=0;j<3;++j)nodes<<","<<r.adjoint.solution[3*i+j];for(bool b:p.prescribed_displacements[i].active)nodes<<","<<b;for(double v:p.prescribed_displacements[i].value)nodes<<","<<v;nodes<<"\n";}
  for(std::size_t e=0;e<count;++e){cells<<id<<","<<e;for(auto j:mesh.elements[e])cells<<","<<j;auto m=p.cell_materials[e];cells<<","<<m.young_modulus<<","<<m.poisson_ratio<<","<<p.cell_thermal_expansion_per_kelvin[e]<<","<<p.cell_temperature_change_kelvin[e]<<","<<r.d_objective_d_cell_expansion[e]<<","<<r.d_objective_d_cell_temperature[e]<<"\n";}
 }
 std::cout<<"9 native adjoint cases; "<<total<<" central differences; "<<27+2*total<<" actual solves\n";
}
