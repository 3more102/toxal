#include "toxal/physics/cartesian_tetra_heat_3d.hpp"
#include "toxal/fem/energy_balance_3d.hpp"
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
using namespace toxal;using namespace physics;namespace fs=std::filesystem;
constexpr double K=1.7;
int main(int argc,char**argv){
 if(argc!=2)return 2;fs::path out=argv[1];fs::create_directories(out);
 std::ofstream su(out/"summary.csv"),no(out/"nodes.csv"),ce(out/"cells.csv"),so(out/"source.csv"),ti(out/"timing.csv"),opt(out/"optical.csv");
 for(auto* f:{&su,&no,&ce,&so,&ti,&opt})*f<<std::setprecision(17);
 su<<"case,N,kind,skew,L,flux,nodes,tets,candidates,intersections,source_W,deposited_W,max_src_vol_defect,max_tet_vol_defect,max_moment_defect,thermal_generated_W,wall_W,balance_W\n";
 no<<"case,node,x,y,z,load_W,T_K\n";
 ce<<"case,cell,n0,n1,n2,n3,q_W_m3\n";
 so<<"case,source,i,j,k,x0,x1,y0,y1,z0,z1,q_W_m3,covered_m3\n";
 ti<<"case,project_seconds,thermal_seconds\n";
 opt<<"case,slab,lo_m,hi_m,eps_real,eps_imag,absorptance,R,T,A,incident_W,absorbed_W\n";
 unsigned id=0;
 for(unsigned N:{2u,4u,8u})for(unsigned kind:{0u,1u,2u})for(unsigned skew:{0u,1u}){
  ++id;double L=kind==2?0x1p-20:1.;
  auto box=fem::make_box_mesh_3d(0,L,0,L,0,L,N,N,N);
  if(skew)for(auto& p:box.mesh.nodes)if(p.x>0&&p.x<L&&p.y>0&&p.y<L&&p.z>0&&p.z<L){
       const double amp=.13*L/N; p.x+=amp*sin(4*p.y/L);p.y-=amp*cos(3*p.z/L);p.z+=amp*sin(5*p.x/L);
  }
  // Nonuniform source faces in every axis, intentionally not aligned with
  // most target tetra faces, including slanted skew interior tetrahedra.
  const fvm::CartesianCellFaces3D faces{{{0.,.23*L,.61*L,L},{0.,.19*L,.73*L,L},{0.,.17*L,.58*L,L}}};
  std::vector<double> q(27);double flux=0;
  CartesianTetraHeat3D r;auto start=std::chrono::steady_clock::now();
  if(kind==2){
   flux=2e8;constexpr unsigned ns=64;
   std::vector<double> planes(ns+1);std::vector<optics::Complex> eps(ns);
   for(unsigned j=0;j<=ns;++j)planes[j]=L*j/ns;
   for(unsigned j=0;j<ns;++j)eps[j]=j<ns/2?optics::Complex(2.0,.06):optics::Complex(3.1,.28);
   auto o=project_cartesian_optical_tetra_heat_3d(faces,planes,eps,{650e-9,1.,1.35,flux},box.mesh);
   r=std::move(o.tetrahedral);q=o.cartesian.cell_density_W_m3;
   for(unsigned j=0;j<ns;++j)opt<<id<<','<<j<<','<<planes[j]<<','<<planes[j+1]<<','<<eps[j].real()<<','<<eps[j].imag()<<','<<o.cartesian.optical.cell_absorptance[j]<<','<<o.cartesian.optical.reflectance<<','<<o.cartesian.optical.transmittance<<','<<o.cartesian.optical.absorptance<<','<<o.cartesian.incident_W<<','<<o.cartesian.absorbed_W<<'\n';
  }else{
   for(unsigned k=0;k<3;++k)for(unsigned j=0;j<3;++j)for(unsigned i=0;i<3;++i)
      q[i+3*(j+3*k)]=kind==0?10.+3*i+5*j+7*k:10.+7*k;
   r=project_cartesian_tetra_heat_3d(faces,q,box.mesh);
  }
  const auto project_s=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  fem::ScalarDiffusion3DProblem p;p.mesh=box.mesh;p.diffusivity=[](double,double,double){return K;};
  for(std::size_t i=0;i<box.mesh.nodes.size();++i)if(box.mesh.nodes[i].z==0||box.mesh.nodes[i].z==L)p.dirichlet_constraints.push_back({i,300});
  const linalg::SolverOptions opts{4000,2e-11,1e-21,linalg::PreconditionerType::IncompleteCholesky0};
  start=std::chrono::steady_clock::now();
  auto t=fem::solve_scalar_diffusion_3d_with_assembled_load(p,r.nodal_load_W,opts);
  if(!t.linear_solver.converged){std::cerr<<"thermal cap "<<id<<'\n';return 3;}
  auto audit=fem::evaluate_diffusion_energy_balance_3d_with_assembled_load(p,t.values,r.nodal_load_W);
  const auto thermal_s=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  su<<id<<','<<N<<','<<kind<<','<<skew<<','<<L<<','<<flux<<','<<box.mesh.nodes.size()<<','<<box.mesh.elements.size()<<','<<r.candidate_pairs<<','<<r.positive_intersections<<','<<r.source_power_W<<','<<r.deposited_power_W<<','<<r.max_relative_source_volume_defect<<','<<r.max_relative_tetra_volume_defect<<','<<r.max_normalized_first_moment_defect<<','<<audit.generated_heat<<','<<audit.constraint_outward_heat<<','<<audit.signed_balance_defect<<'\n';
  ti<<id<<','<<project_s<<','<<thermal_s<<'\n';
  for(std::size_t i=0;i<box.mesh.nodes.size();++i){auto v=box.mesh.nodes[i];no<<id<<','<<i<<','<<v.x<<','<<v.y<<','<<v.z<<','<<r.nodal_load_W[i]<<','<<t.values[i]<<'\n';}
  for(std::size_t i=0;i<box.mesh.elements.size();++i){auto c=box.mesh.elements[i];ce<<id<<','<<i<<','<<c[0]<<','<<c[1]<<','<<c[2]<<','<<c[3]<<','<<r.cell_density_W_m3[i]<<'\n';}
  for(unsigned k=0;k<3;++k)for(unsigned j=0;j<3;++j)for(unsigned i=0;i<3;++i){auto c=i+3*(j+3*k);so<<id<<','<<c<<','<<i<<','<<j<<','<<k<<','<<faces[0][i]<<','<<faces[0][i+1]<<','<<faces[1][j]<<','<<faces[1][j+1]<<','<<faces[2][k]<<','<<faces[2][k+1]<<','<<q[c]<<','<<r.source_cell_covered_volume_m3[c]<<'\n';}
  if(N==8&&skew==1&&kind==0){
   std::ofstream v(out/"cartesian_tetra_coupon.vtk");v<<std::setprecision(17)<<"# vtk DataFile Version 3.0\nNative Cartesian-to-tetra heat transfer\nASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS "<<box.mesh.nodes.size()<<" double\n";for(auto p:box.mesh.nodes)v<<p.x<<' '<<p.y<<' '<<p.z<<'\n';
   v<<"CELLS "<<box.mesh.elements.size()<<' '<<5*box.mesh.elements.size()<<'\n';for(auto c:box.mesh.elements)v<<"4 "<<c[0]<<' '<<c[1]<<' '<<c[2]<<' '<<c[3]<<'\n';
   v<<"CELL_TYPES "<<box.mesh.elements.size()<<'\n';for(auto c:box.mesh.elements)v<<"10\n";
   v<<"POINT_DATA "<<box.mesh.nodes.size()<<"\nSCALARS nodal_load_W double 1\nLOOKUP_TABLE default\n";for(double q:r.nodal_load_W)v<<q<<'\n';
   v<<"SCALARS temperature_K double 1\nLOOKUP_TABLE default\n";for(double q:t.values)v<<q<<'\n';
   v<<"CELL_DATA "<<box.mesh.elements.size()<<"\nSCALARS average_heat_W_m3 double 1\nLOOKUP_TABLE default\n";for(double q:r.cell_density_W_m3)v<<q<<'\n';
  }
 }
 std::cout<<id<<" native transferred and solved heat configurations\n";
}
