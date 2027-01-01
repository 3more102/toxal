#include "toxal/fem/diffusion_3d.hpp"
#include "alloc_tracker.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <iostream>
#include <array>
using namespace toxal;using namespace toxal::fem;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::create_directories(argv[1]);std::string dir=argv[1];
 auto csv=[&](auto n,auto h){std::ofstream f(dir+"/"+n);f<<std::setprecision(17)<<h<<"\n";return f;};
 auto nd=csv("nodes.csv","n,case,i,x,y,z,fixed,boundary,load,field,action");
 auto ce=csv("cells.csv","n,case,e,a,b,c,d,xx,yy,zz,xy,xz,yz,source");
 auto so=csv("solutions.csv","n,case,method,i,value");
 auto su=csv("summary.csv","n,case,method,converged,iterations,initial_residual,residual,applications,factors");
 auto co=csv("cost.csv","n,case,method,us,peak");
 auto path=csv("pathology.csv","case,xx,yy,zz,xy,xz,yz,u0,u1,u2,u3,a0,a1,a2,a3");
 for(unsigned n:{2u,4u,6u})for(unsigned c=0;c<4;++c){
  auto box=make_box_mesh_3d(0,1,0,1,0,1,n,n,n);ScalarDiffusion3DProblem p;p.mesh=box.mesh;
  std::vector<double> load(p.mesh.nodes.size()),field(p.mesh.nodes.size());std::vector<bool> fixed(p.mesh.nodes.size());
  const double contrast[]={1,100,10000,1000000};
  for(std::size_t i=0;i<p.mesh.nodes.size();++i){
   auto x=p.mesh.nodes[i];fixed[i]=x.x==0||x.x==1||x.y==0||x.y==1||x.z==0||x.z==1;
   if(fixed[i])p.dirichlet_constraints.push_back({i,0});
   load[i]=.001*std::sin(double(i)*.37);
   field[i]=.2*x.x+.4*x.y-.3*x.z+.1*std::sin(double(i)*.53);
  }
  for(std::size_t e=0;e<p.mesh.elements.size();++e){
   auto t=p.mesh.elements[e];double sx=contrast[c],sy=1,sz=(c==3?1e-3:2.);
   double scale=(e%3==0?std::sqrt(contrast[c]):1);
   // Rotated SPD xy block; moderate off-axis terms, alternating orientation.
   double sign=e%2==0?1:-1;
   SymmetricTensor3D k{scale*(.64*sx+.36*sy),scale*(.36*sx+.64*sy),scale*sz,sign*scale*.48*(sx-sy),0,0};
   double source=.1+.02*(e%5);p.cell_diffusivity_tensors.push_back(k);p.cell_source.push_back(source);
   ce<<n<<','<<c<<','<<e<<','<<t[0]<<','<<t[1]<<','<<t[2]<<','<<t[3]<<','<<k.xx<<','<<k.yy<<','<<k.zz<<','<<k.xy<<','<<k.xz<<','<<k.yz<<','<<source<<"\n";
  }
  auto action=apply_matrix_free_tensor_volume_3d(p.mesh,p.cell_diffusivity_tensors,field);
  for(std::size_t i=0;i<p.mesh.nodes.size();++i){auto x=p.mesh.nodes[i];nd<<n<<','<<c<<','<<i<<','<<x.x<<','<<x.y<<','<<x.z<<','<<fixed[i]<<",0,"<<load[i]<<','<<field[i]<<','<<action[i]<<"\n";}
  linalg::SolverOptions o{4000,1e-10,1e-12,linalg::PreconditionerType::Jacobi};
  for(unsigned m=0;m<2;++m){
   alloc::start();auto start=std::chrono::steady_clock::now();
   ScalarDiffusion3DResult r;std::size_t apps=0,factors=0;
   if(m==0)r=solve_scalar_diffusion_3d_with_assembled_load(p,load,o);
   else{auto v=solve_scalar_diffusion_matrix_free_3d(p,o,load);apps=v.operator_applications;factors=v.stored_volume_factors;r=std::move(v.forward);}
   auto elapsed=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();auto mem=alloc::stop();
   co<<n<<','<<c<<','<<m<<','<<elapsed<<','<<mem.peak<<"\n";
   su<<n<<','<<c<<','<<m<<','<<r.linear_solver.converged<<','<<r.linear_solver.iterations<<','<<r.linear_solver.initial_residual_norm<<','<<r.linear_solver.residual_norm<<','<<apps<<','<<factors<<"\n";
   for(std::size_t i=0;i<r.values.size();++i)so<<n<<','<<c<<','<<m<<','<<i<<','<<r.values[i]<<"\n";
  }
 }
 TetrahedralMesh3D mesh{{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},{{0,1,2,3}}};
 for(unsigned c=0;c<6;++c){
  std::array<SymmetricTensor3D,1> k{};std::array<double,4> u{};
  if(c==0){k[0]={1e300,1,1e-300,0,0,0};u={1,1,2,3};}
  if(c==1){k[0]={1e-308,1,1,0,0,0};u={-1e308,1e308,-1e308,-1e308};}
  if(c==2){k[0]={1e300,1e-300,1,.25,.1,0};k[0].xz=1e149;u={0,0,1,1};}
  if(c==3){k[0]={1e300,1,1e-300,0,0,0};u.fill(1e308);}
  if(c==4){k[0]={1e-300,1e-300,1e300,0,0,0};u={0,1e300,1e300,0};}
  if(c==5){k[0]={1e100,1e100,1,5e99,0,0};u={0,1e-100,-2e-100,.25};}
  auto a=apply_matrix_free_tensor_volume_3d(mesh,k,u);
  auto t=k[0];path<<c<<','<<t.xx<<','<<t.yy<<','<<t.zz<<','<<t.xy<<','<<t.xz<<','<<t.yz;
  for(double x:u)path<<','<<x;for(double x:a)path<<','<<x;path<<"\n";
 }
 std::cout<<"12 actual tensor action fixtures, 24 native assembled/matrix-free solves, 6 pathological volume actions\n";
}
