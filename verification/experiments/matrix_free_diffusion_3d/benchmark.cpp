#include "toxal/fem/diffusion_3d.hpp"
#include "toxal/fem/energy_balance_3d.hpp"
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
 auto summary=stream(dir/"summary.csv","id,n,mode,nodes,cells,method,iters,residual,converged,applications,volume_factors,robin_factors,balance");
 auto nodes=stream(dir/"nodes.csv","id,node,x,y,z,fixed,value,csr,mf");
 auto cells=stream(dir/"cells.csv","id,cell,a,b,c,d,k,q");
 auto faces=stream(dir/"faces.csv","id,a,b,c,kind,coefficient,ambient");
 auto cost=stream(dir/"cost.csv","id,method,us,peak,requests");
 linalg::SolverOptions opts{6000,1e-11,1e-13,linalg::PreconditionerType::Jacobi};
 for(unsigned n:{4,8,16,24})for(int mode:{0,1,2}){
  auto id=std::to_string(n)+"_"+std::to_string(mode);fem::ScalarDiffusion3DProblem p;
  auto box=fem::make_box_mesh_3d(0,1,0,.5,0,.5,n,n/2,n/2);p.mesh=box.mesh;
  std::vector<bool> fixed(p.mesh.nodes.size());std::vector<double> val(fixed.size());
  for(std::size_t i=0;i<fixed.size();++i){
   auto x=p.mesh.nodes[i].x;
   if(x==0||(x==1&&mode!=2)){fixed[i]=true;val[i]=300+10*x;p.dirichlet_constraints.push_back({i,val[i]});}
  }
  for(std::size_t e=0;e<p.mesh.elements.size();++e){
   auto t=p.mesh.elements[e];double x=0;for(auto j:t)x+=p.mesh.nodes[j].x/4.;
   double k=mode==0?2.:(x<.5?2.:6.);double q=mode==0?40.:(mode==1?(x<.5?30.:10.):15.);
   p.cell_diffusivity.push_back(k);p.cell_source.push_back(q);
   cells<<id<<","<<e;for(auto j:t)cells<<","<<j;cells<<","<<k<<","<<q<<"\n";
  }
  if(mode==2)for(auto f:box.boundary_faces){
   bool right=true,bottom=true;for(auto j:f){right&=p.mesh.nodes[j].x==1;bottom&=p.mesh.nodes[j].z==0;}
   if(right){p.robin_faces.push_back({f,[](double,double,double){return 4.;},[](double,double,double){return 320.;}});faces<<id;for(auto j:f)faces<<","<<j;faces<<",robin,4,320\n";}
   else if(bottom){p.neumann_faces.push_back({f,[](double,double,double){return 1.;}});faces<<id;for(auto j:f)faces<<","<<j;faces<<",neumann,1,0\n";}
  }
  std::vector<double> csr,mf;
  {
   alloc::start();auto start=std::chrono::steady_clock::now();
   auto r=fem::solve_scalar_diffusion_3d(p,opts);
   auto us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();auto a=alloc::stop();
   if(!r.linear_solver.converged)throw std::runtime_error("CSR nonconverged");
   auto b=fem::evaluate_diffusion_energy_balance_3d(p,r.values);
   summary<<id<<","<<n<<","<<mode<<","<<p.mesh.nodes.size()<<","<<p.mesh.elements.size()<<",csr,"<<r.linear_solver.iterations<<","<<r.linear_solver.residual_norm<<","<<r.linear_solver.converged<<",0,0,0,"<<b.signed_balance_defect<<"\n";
   cost<<id<<",csr,"<<us<<","<<a.peak<<","<<a.requests<<"\n";csr=r.values;
  }
  {
   alloc::start();auto start=std::chrono::steady_clock::now();
   auto r=fem::solve_scalar_diffusion_matrix_free_3d(p,opts);
   auto us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();auto a=alloc::stop();
   if(!r.forward.linear_solver.converged)throw std::runtime_error("matrix-free nonconverged");
   auto b=fem::evaluate_diffusion_energy_balance_3d(p,r.forward.values);
   summary<<id<<","<<n<<","<<mode<<","<<p.mesh.nodes.size()<<","<<p.mesh.elements.size()<<",mf,"<<r.forward.linear_solver.iterations<<","<<r.forward.linear_solver.residual_norm<<","<<r.forward.linear_solver.converged<<","<<r.operator_applications<<","<<r.stored_volume_factors<<","<<r.stored_robin_factors<<","<<b.signed_balance_defect<<"\n";
   cost<<id<<",mf,"<<us<<","<<a.peak<<","<<a.requests<<"\n";mf=r.forward.values;
  }
  for(std::size_t i=0;i<fixed.size();++i){auto x=p.mesh.nodes[i];nodes<<id<<","<<i<<","<<x.x<<","<<x.y<<","<<x.z<<","<<fixed[i]<<","<<val[i]<<","<<csr[i]<<","<<mf[i]<<"\n";}
 }
 std::cout<<"24 native solves (12 assembled CSR and 12 matrix-free)\n";
}
