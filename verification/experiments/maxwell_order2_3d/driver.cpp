#include "toxal/physics/maxwell_cavity_order2_3d.hpp"
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
using namespace toxal;
using namespace physics;
namespace fs=std::filesystem;
using Clock=std::chrono::steady_clock;
double elapsed(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
int main(int argc,char**argv){
 if(argc!=2)return 2;fs::path o=argv[1];fs::create_directories(o);
 std::ofstream local(o/"local.csv"),eval(o/"evaluation.csv"),geom(o/"geometry.csv"),summary(o/"summary.csv"),dofs(o/"dofs.csv"),mat(o/"matrices.csv"),eig(o/"eigen.csv"),nodes(o/"nodes.csv"),cells(o/"cells.csv"),timing(o/"timing.csv");
 for(auto*f:{&local,&eval,&geom,&summary,&dofs,&mat,&eig,&nodes,&cells,&timing})*f<<std::setprecision(17);
 local<<"case,i,j,mass,curl\n";eval<<"case,sample,r,s,t,i,vx,vy,vz,cx,cy,cz\n";geom<<"case,local,node,x,y,z\n";
 summary<<"case,nx,ny,nz,Lx,Ly,Lz,eps,mu,N1,N2,nnzK,nnzM,null1,null2,conv1,conv2\n";
 dofs<<"case,free,entity,a,b,c,mode\n";mat<<"case,i,j,K,M\n";eig<<"case,order,mode,lambda,residual\n";
 nodes<<"case,node,x,y,z\n";cells<<"case,cell,a,b,c,d\n";timing<<"case,assembly1_s,assembly2_s,eigen1_s,eigen2_s\n";
 unsigned id=0;
 for(double scale:{.1,1.,10.})for(unsigned shape:{0u,1u,2u}) {
  fem::TetrahedralMesh3D mesh;
  mesh.nodes={{0,0,0},{scale,0,0},{0,scale,0},{0,0,scale}};
  if(shape==1)mesh.nodes={{.2*scale,.3*scale,.1*scale},{1.2*scale,.4*scale,.3*scale},{.1*scale,1.4*scale,.2*scale},{.3*scale,.5*scale,1.7*scale}};
  if(shape==2)mesh.nodes={{0,0,0},{1.1*scale,.1*scale,0},{.4*scale,.35*scale,.1*scale},{.2*scale,.12*scale,.25*scale}};
  fem::Tetrahedron3D perm{0,1,2,3};
  do {
   ++id;mesh.elements={perm};
   const auto e=fem::make_nedelec_order2_tetrahedron_3d(mesh,0);
   const auto m=fem::nedelec_order2_element_matrices_3d(e);
   for(unsigned a=0;a<4;++a){auto p=mesh.nodes[perm[a]];geom<<id<<','<<a<<','<<perm[a]<<','<<p.x<<','<<p.y<<','<<p.z<<'\n';}
   for(unsigned i=0;i<20;++i)for(unsigned j=0;j<20;++j)local<<id<<','<<i<<','<<j<<','<<m.mass[i][j]<<','<<m.curl_curl[i][j]<<'\n';
   for(unsigned q=0;q<10;++q){
    const double r=(1+(q*3)%7)/24.,s=(1+(q*2)%7)/25.,t=(1+(q*5)%7)/26.;
    const auto v=fem::evaluate_nedelec_order2_3d(e,r,s,t);
    for(unsigned i=0;i<20;++i){eval<<id<<','<<q<<','<<r<<','<<s<<','<<t<<','<<i;for(double x:v.value[i])eval<<','<<x;for(double x:v.curl[i])eval<<','<<x;eval<<'\n';}
   }
  }while(std::next_permutation(perm.begin(),perm.end()));
 }
 id=0;
 struct Case{unsigned nx,ny,nz;double Lx,Ly,Lz,eps,mu;};
 for(auto c:{Case{1,1,1,1,1,1,1,1},Case{2,2,2,1,1,1,1,1},Case{3,3,3,1,1,1,1,1},
             Case{2,2,3,1,.8,1.2,1,1},Case{2,2,2,1,1,1,4,1},Case{2,2,2,.5,.5,.5,1,2}}) {
  ++id;
  const auto mesh=fem::make_box_mesh_3d(0,c.Lx,0,c.Ly,0,c.Lz,c.nx,c.ny,c.nz).mesh;
  std::vector<MaxwellCellMaterial3D> materials(mesh.elements.size(),{{c.eps,0},c.mu});
  auto t=Clock::now();const auto low=assemble_maxwell_cavity_3d(mesh,materials);const double a1=elapsed(t);
  t=Clock::now();const auto high=assemble_maxwell_cavity_order2_3d(mesh,materials);const double a2=elapsed(t);
  t=Clock::now();const auto r1=solve_maxwell_cavity_3d(low,6);const double e1=elapsed(t);
  t=Clock::now();MaxwellCavityOrder2Result3D r2;
  if(high.free_dofs.size()<=512)r2=solve_maxwell_cavity_order2_3d(high,6);
  const double e2=elapsed(t);
  if(!r1.converged||(!r2.converged&&high.free_dofs.size()<=512))throw std::runtime_error("native eigen solve failed");
  summary<<id<<','<<c.nx<<','<<c.ny<<','<<c.nz<<','<<c.Lx<<','<<c.Ly<<','<<c.Lz<<','<<c.eps<<','<<c.mu<<','<<low.free_edges.size()<<','<<high.free_dofs.size()<<','<<high.stiffness.non_zeros()<<','<<high.mass.non_zeros()<<','<<r1.nullspace_dimension<<','<<r2.nullspace_dimension<<','<<r1.converged<<','<<r2.converged<<'\n';
  timing<<id<<','<<a1<<','<<a2<<','<<e1<<','<<(high.free_dofs.size()<=512?e2:0.)<<'\n';
  for(unsigned i=0;i<mesh.nodes.size();++i){auto p=mesh.nodes[i];nodes<<id<<','<<i<<','<<p.x<<','<<p.y<<','<<p.z<<'\n';}
  for(unsigned i=0;i<mesh.elements.size();++i){auto e=mesh.elements[i];cells<<id<<','<<i;for(auto j:e)cells<<','<<j;cells<<'\n';}
  for(unsigned i=0;i<high.free_dofs.size();++i){const auto& d=high.dofs[high.free_dofs[i]];dofs<<id<<','<<i<<','<<static_cast<unsigned>(d.entity)<<','<<d.nodes[0]<<','<<d.nodes[1]<<','<<d.nodes[2]<<','<<d.mode<<'\n';}
  for(unsigned i=0;i<high.free_dofs.size();++i)for(unsigned j=0;j<high.free_dofs.size();++j){
   double k=high.stiffness.at(i,j),m=high.mass.at(i,j);if(k!=0||m!=0)mat<<id<<','<<i<<','<<j<<','<<k<<','<<m<<'\n';
  }
  for(unsigned i=0;i<r1.modes.size();++i)eig<<id<<",1,"<<i<<','<<r1.modes[i].vacuum_wavenumber_squared<<','<<r1.modes[i].relative_residual<<'\n';
  for(unsigned i=0;i<r2.modes.size();++i)eig<<id<<",2,"<<i<<','<<r2.modes[i].vacuum_wavenumber_squared<<','<<r2.modes[i].relative_residual<<'\n';
 }
 std::cout<<"216 permuted element cases, 6 cavity assemblies (5 bounded native order2 eigensolves)\n";
}
