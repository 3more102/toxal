#include "toxal/physics/optical_electrothermal_3d.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
using namespace toxal;using namespace physics;namespace fs=std::filesystem;
constexpr double L=1e-6;
const linalg::SolverOptions solver{4000,1e-11,1e-21,linalg::PreconditionerType::IncompleteCholesky0};
OpticalElectrothermal3DProblem fixture(unsigned n,unsigned skew,double beta,unsigned no,unsigned variant) {
 auto b=fem::make_box_mesh_3d(0,L,0,L,0,L,n,n,n);
 if(skew)for(auto& v:b.mesh.nodes)if(v.x>0&&v.x<L&&v.y>0&&v.y<L&&v.z>0&&v.z<L){
  double a=.11*L/n;v.x+=a*sin(4*v.y/L);v.y-=a*cos(3*v.z/L);v.z+=a*sin(5*v.x/L);
 }
 OpticalElectrothermal3DProblem p;p.electrical.mesh=p.thermal.mesh=b.mesh;
 p.electrical.cell_diffusivity.assign(b.mesh.elements.size(),1000.);
 p.thermal.cell_diffusivity.assign(b.mesh.elements.size(),1.7);
 p.thermal.cell_source.assign(b.mesh.elements.size(),variant==4?0.:2e12);
 p.conductivity_relative_slope_per_K.assign(b.mesh.elements.size(),beta);
 for(std::size_t i=0;i<b.mesh.nodes.size();++i) {
  const double z=b.mesh.nodes[i].z;if(z==0||z==L){
   p.electrical.dirichlet_constraints.push_back({i,variant==4?0.:.2*z/L});
   p.thermal.dirichlet_constraints.push_back({i,300.});
  }
 }
 p.optical_heat_cells={{{0.,.23*L,.61*L,L},{0.,.19*L,.73*L,L},{0.,.17*L,.58*L,L}}};
 for(unsigned i=0;i<=no;++i)p.optical_planes_m.push_back(L*i/no);
 for(unsigned i=0;i<no;++i)p.optical_relative_permittivity.push_back(variant==2?optics::Complex{2.3,.15}:i<no/2?optics::Complex{2.,.06}:optics::Complex{3.1,.28});
 p.illumination={650e-9,1.,1.35,variant==4?0.:2e8};return p;
}
int main(int argc,char**argv) {
 if(argc!=2)return 2;fs::path out=argv[1];fs::create_directories(out);
 std::ofstream summary(out/"summary.csv"),nodes(out/"nodes.csv"),cells(out/"cells.csv"),source(out/"source.csv"),opt(out/"optical.csv"),hist(out/"history.csv"),terminals(out/"terminals.csv"),timing(out/"timing.csv");
 for(auto*f:{&summary,&nodes,&cells,&source,&opt,&hist,&terminals,&timing})*f<<std::setprecision(17);
 summary<<"id,N,skew,beta,optical_n,variant,status,iterations,nodes,tets,R,T,A,incident_W,optical_W,deposited_W,base_W,joule_W,terminal_power_W,terminal_current_A,sum_abs_terminal_A,max_free_A,thermal_generated_W,thermal_wall_W,thermal_balance_W,source_partition_W,max_T_K,temp_defect_K,sigma_defect\n";
 nodes<<"id,node,x,y,z,V,T_used_K,T_K,optical_load_W\n";
 cells<<"id,cell,a,b,c,d,sigma_S_m,joule_W_m3,base_W_m3,optical_average_W_m3\n";
 source<<"id,cell,x0,x1,y0,y1,z0,z1,q_W_m3,covered_m3\n";
 opt<<"id,slab,lo,hi,eps_re,eps_im,absorption\n";
 hist<<"id,iteration,temp_defect_K,sigma_defect,joule_W,optical_W,balance_W\n";
 terminals<<"id,node,V,outward_A,input_W\n";timing<<"id,seconds\n";
 unsigned id=0;
 auto run=[&](unsigned n,unsigned skew,double beta,unsigned no,unsigned variant){
  ++id;auto p=fixture(n,skew,beta,no,variant);
  OpticalElectrothermal3DOptions options;
  if(variant==1)options.max_iterations=1;
  if(variant==2)options.maximum_conductivity_factor=1.08;
  auto start=std::chrono::steady_clock::now();
  const auto r=solve_optical_electrothermal_3d(p,options,solver,solver);
  const double secs=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  if((variant==1||variant==2)?r.converged():!r.converged())throw std::runtime_error("unexpected coupled convergence outcome");
  if(variant==2&&r.status!=OpticalElectrothermal3DStatus::ConductivityBound)throw std::runtime_error("wrong bound status");
  const auto& a=r.ledger;const auto& o=r.optical.cartesian.optical;const auto& pr=r.optical.tetrahedral;
  summary<<id<<','<<n<<','<<skew<<','<<beta<<','<<no<<','<<variant<<','<<static_cast<int>(r.status)<<','<<r.history.size()<<','<<p.thermal.mesh.nodes.size()<<','<<p.thermal.mesh.elements.size()<<','<<o.reflectance<<','<<o.transmittance<<','<<o.absorptance<<','<<r.optical.cartesian.incident_W<<','<<a.optical_absorbed_W<<','<<a.optical_deposited_W<<','<<a.base_generated_W<<','<<a.joule_power_W<<','<<a.terminal_input_power_W<<','<<a.total_terminal_outward_current_A<<','<<a.sum_abs_terminal_current_A<<','<<a.max_free_current_residual_A<<','<<a.thermal_generated_W<<','<<a.thermal_balance.constraint_outward_heat<<','<<a.thermal_balance.signed_balance_defect<<','<<a.source_partition_defect_W<<','<<*std::max_element(r.thermal.values.begin(),r.thermal.values.end())<<','<<r.history.back().max_temperature_defect_K<<','<<r.history.back().max_relative_conductivity_defect<<'\n';
  timing<<id<<','<<secs<<'\n';
  for(std::size_t i=0;i<p.thermal.mesh.nodes.size();++i){const auto v=p.thermal.mesh.nodes[i];nodes<<id<<','<<i<<','<<v.x<<','<<v.y<<','<<v.z<<','<<r.dc.electrical_solution.values[i]<<','<<r.temperature_used_K[i]<<','<<r.thermal.values[i]<<','<<pr.nodal_load_W[i]<<'\n';}
  for(std::size_t i=0;i<p.thermal.mesh.elements.size();++i){const auto c=p.thermal.mesh.elements[i];cells<<id<<','<<i<<','<<c[0]<<','<<c[1]<<','<<c[2]<<','<<c[3]<<','<<r.conductivity_used_S_m[i]<<','<<r.dc.joule_density[i]<<','<<p.thermal.cell_source[i]<<','<<pr.cell_density_W_m3[i]<<'\n';}
  const auto f=p.optical_heat_cells;
  for(unsigned k=0;k<3;++k)for(unsigned j=0;j<3;++j)for(unsigned i=0;i<3;++i){auto c=i+3*(j+3*k);source<<id<<','<<c<<','<<f[0][i]<<','<<f[0][i+1]<<','<<f[1][j]<<','<<f[1][j+1]<<','<<f[2][k]<<','<<f[2][k+1]<<','<<r.optical.cartesian.cell_density_W_m3[c]<<','<<pr.source_cell_covered_volume_m3[c]<<'\n';}
  for(unsigned i=0;i<no;++i)opt<<id<<','<<i<<','<<p.optical_planes_m[i]<<','<<p.optical_planes_m[i+1]<<','<<p.optical_relative_permittivity[i].real()<<','<<p.optical_relative_permittivity[i].imag()<<','<<o.cell_absorptance[i]<<'\n';
  for(auto h:r.history)hist<<id<<','<<h.iteration<<','<<h.max_temperature_defect_K<<','<<h.max_relative_conductivity_defect<<','<<h.joule_power_W<<','<<h.optical_deposited_W<<','<<h.thermal_balance_defect_W<<'\n';
  for(auto h:a.terminals)terminals<<id<<','<<h.node<<','<<h.voltage_V<<','<<h.outward_current_A<<','<<h.input_power_W<<'\n';
  if(n==8&&skew==1&&beta==.01&&variant==0){
   std::ofstream v(out/"coupled_coupon.vtk");v<<std::setprecision(17)<<"# vtk DataFile Version 3.0\nSynthetic coupled optical/DC/thermal coupon\nASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS "<<p.thermal.mesh.nodes.size()<<" double\n";
   for(auto t:p.thermal.mesh.nodes)v<<t.x<<' '<<t.y<<' '<<t.z<<'\n';
   v<<"CELLS "<<p.thermal.mesh.elements.size()<<' '<<5*p.thermal.mesh.elements.size()<<"\n";for(auto c:p.thermal.mesh.elements)v<<"4 "<<c[0]<<' '<<c[1]<<' '<<c[2]<<' '<<c[3]<<'\n';
   v<<"CELL_TYPES "<<p.thermal.mesh.elements.size()<<"\n";for(auto c:p.thermal.mesh.elements){(void)c;v<<"10\n";}
   v<<"POINT_DATA "<<p.thermal.mesh.nodes.size()<<"\n";
   const char* labels[]{"voltage_V","temperature_K","optical_load_W"};
   unsigned j=0;for(auto a:{&r.dc.electrical_solution.values,&r.thermal.values,&pr.nodal_load_W}){v<<"SCALARS "<<labels[j++]<<" double 1\nLOOKUP_TABLE default\n";for(double b:*a)v<<b<<'\n';}
   v<<"CELL_DATA "<<p.thermal.mesh.elements.size()<<"\n";
   const char* cl[]{"sigma_S_m","joule_W_m3","optical_average_W_m3"};j=0;for(auto a:{&r.conductivity_used_S_m,&r.dc.joule_density,&pr.cell_density_W_m3}){v<<"SCALARS "<<cl[j++]<<" double 1\nLOOKUP_TABLE default\n";for(double b:*a)v<<b<<'\n';}
  }
 };
 for(unsigned n:{2u,4u,8u})for(unsigned skew:{0u,1u})for(double beta:{0.,-.01,.01})run(n,skew,beta,128,0);
 for(unsigned no:{16u,32u,64u,128u})run(2,0,.01,no,3);
 run(2,0,.01,64,1);run(2,0,.01,64,2);run(2,0,0.,64,4);
 std::cout<<id<<" optical/DC/thermal cases incl 18 mesh feedback +4 optical mesh +2 failure +dark\n";
}
