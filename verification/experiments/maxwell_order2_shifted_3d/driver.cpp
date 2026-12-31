#include "toxal/physics/maxwell_order2_shifted_solver_3d.hpp"
#include <iostream>
#include <iomanip>
#include <cmath>
#include <chrono>
using namespace toxal;using namespace physics;
int main(int argc,char**){
 std::cout<<std::setprecision(17);size_t id=0;
 for(int n:{1,2,3,4})for(double alpha:{.1,1.,10.,100.})for(int hetero:{0,1}){if(n==4&&alpha!=10.)continue;
  auto mesh=fem::make_box_mesh_3d(0,1,0,.8,0,1.2,n,n,n).mesh;
  std::vector<MaxwellCellMaterial3D> materials(mesh.elements.size(),{{1,0},1});
  if(hetero)for(size_t e=0;e<materials.size();e++)if(e%5==0){materials[e].relative_permittivity={25,0};materials[e].relative_permeability=3;}
  auto a=assemble_maxwell_cavity_order2_3d(mesh,materials);
  auto start=std::chrono::steady_clock::now();
  auto s=prepare_maxwell_order2_shifted_3d(a,alpha,MaxwellOrder2ShiftPreconditioner3D::ScalarDiagonal);
  auto mid=std::chrono::steady_clock::now();
  auto p=prepare_maxwell_order2_shifted_3d(a,alpha);
  auto end=std::chrono::steady_clock::now();
  std::vector<double>x(a.free_dofs.size());for(size_t i=0;i<x.size();i++)x[i]=std::sin(.731*(i+1));
  auto b=p.original.multiply(x);
  auto t0=std::chrono::steady_clock::now();auto r=solve_maxwell_order2_shifted_3d(s,b,6000,1e-9,1e-14);auto t1=std::chrono::steady_clock::now();
  auto t=solve_maxwell_order2_shifted_3d(p,b,6000,1e-9,1e-14);auto t2=std::chrono::steady_clock::now();
  if(!r.converged||!t.converged)throw std::runtime_error("qualified fixture failed original residual");
  auto sec=[](auto a,auto b){return std::chrono::duration<double>(b-a).count();};
  if(argc>1){std::cout<<id++<<','<<n<<','<<x.size()<<','<<alpha<<','<<hetero<<','<<sec(start,mid)<<','<<sec(mid,end)<<','<<sec(t0,t1)<<','<<sec(t1,t2)<<','<<r.scaled_solver.iterations<<','<<t.scaled_solver.iterations<<'\n';continue;}
  std::cout<<"R,"<<id<<','<<n<<','<<x.size()<<','<<alpha<<','<<hetero<<','<<r.scaled_solver.iterations<<','<<t.scaled_solver.iterations<<','<<r.original_relative_residual<<','<<t.original_relative_residual<<','<<s.scaled.non_zeros()<<','<<p.scaled.non_zeros()<<'\n';
  for(size_t i=0;i<x.size();i++)std::cout<<"X,"<<id<<','<<i<<','<<x[i]<<','<<b[i]<<','<<r.field[i]<<','<<t.field[i]<<'\n';
  // Sparse operator evidence. One K/M assembly per fixture; actual shifted
  // and transformed native entries independently reconstructed by oracle.
  a.stiffness.for_each_nonzero([&](size_t i,size_t j,double v){std::cout<<"K,"<<id<<','<<i<<','<<j<<','<<v<<'\n';});
  a.mass.for_each_nonzero([&](size_t i,size_t j,double v){std::cout<<"M,"<<id<<','<<i<<','<<j<<','<<v<<'\n';});
  s.scaled.for_each_nonzero([&](size_t i,size_t j,double v){std::cout<<"D,"<<id<<','<<i<<','<<j<<','<<v<<'\n';});
  p.scaled.for_each_nonzero([&](size_t i,size_t j,double v){std::cout<<"B,"<<id<<','<<i<<','<<j<<','<<v<<'\n';});
  for(size_t i=0;i<p.blocks.size();i++){auto q=p.blocks[i];std::cout<<"T,"<<id<<','<<i<<','<<q.t00<<','<<q.t01<<','<<q.t11<<'\n';}
  ++id;
 }
}
