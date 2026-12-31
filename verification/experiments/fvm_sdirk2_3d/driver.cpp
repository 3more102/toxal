#include "toxal/fvm/transient_heat_3d.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <cmath>
using namespace toxal::fvm;
TransientHeat3DProblem box(std::size_t nx,std::size_t ny,std::size_t nz){TransientHeat3DProblem p;p.spatial.nx=nx;p.spatial.ny=ny;p.spatial.nz=nz;p.spatial.width_m=p.spatial.height_m=p.spatial.depth_m=1;auto N=nx*ny*nz;p.spatial.conductivity_W_m_K.assign(N,1);p.volumetric_capacity_J_m3_K.assign(N,1);p.initial_temperature_K.assign(N,300);return p;}
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path o=argv[1];std::filesystem::create_directories(o);std::ofstream s(o/"summary.csv"),d(o/"fields.csv"),e(o/"ledger.csv"),t(o/"timing.csv");
 for(auto*f:{&s,&d,&e,&t})*f<<std::setprecision(17);
 s<<"case,variant,method,steps,dt,nx,ny,nz,param,state,factor_builds,mg_builds,accepted,max_global,max_cell\n";d<<"case,cell,initial,final,k,C,source\n";e<<"case,step,time,source,outward,stored,balance,max_cell,iterations\n";t<<"case,seconds\n";
 unsigned id=0;
 auto run=[&](TransientHeat3DProblem p,unsigned variant,unsigned method,double param){
  ++id;const toxal::linalg::SolverOptions opt{3000,2e-13,1e-16,p.spatial.geometric_multigrid?toxal::linalg::PreconditionerType::None:toxal::linalg::PreconditionerType::IncompleteCholesky0};
  const auto start=std::chrono::steady_clock::now();p.scheme=method==1?HeatTimeScheme::CrankNicolson:HeatTimeScheme::BackwardEuler;
  auto r=method==2?solve_transient_heat_sdirk2_3d(p,opt):solve_transient_heat_3d(p,opt);
  double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();if(r.state!=HeatRunState::Complete)return false;
  double mg=0,mc=0;unsigned idx=0;for(auto a:r.accepted){mg=std::max(mg,std::abs(a.signed_balance_defect_J));mc=std::max(mc,a.max_cell_balance_defect_J);e<<id<<','<<++idx<<','<<a.time_s<<','<<a.source_J<<','<<a.outward_J<<','<<a.stored_J<<','<<a.signed_balance_defect_J<<','<<a.max_cell_balance_defect_J<<','<<a.linear_iterations<<'\n';}
  s<<id<<','<<variant<<','<<method<<','<<p.steps<<','<<p.dt_s<<','<<p.spatial.nx<<','<<p.spatial.ny<<','<<p.spatial.nz<<','<<param<<','<<static_cast<int>(r.state)<<','<<r.factor_builds<<','<<r.multigrid_hierarchy_builds<<','<<r.accepted.size()<<','<<mg<<','<<mc<<'\n';
  for(unsigned i=0;i<r.temperature_K.size();++i)d<<id<<','<<i<<','<<p.initial_temperature_K[i]<<','<<r.temperature_K[i]<<','<<p.spatial.conductivity_W_m_K[i]<<','<<p.volumetric_capacity_J_m3_K[i]<<','<<(p.spatial.source_W_m3.empty()?0:p.spatial.source_W_m3[i])<<'\n';
  t<<id<<','<<elapsed<<'\n';return true;
 };
 for(double z:{-.01,-.1,-1.,-3.,-10.,-100.,-1000.})for(unsigned method:{0,1,2}){auto p=box(2,1,1);p.initial_temperature_K={301,299};p.dt_s=-z/8;p.steps=1;p.energy_limit_J=1e-9;if(!run(p,0,method,z))return 3;}
 for(unsigned n:{8,16,32,64})for(unsigned method:{0,1,2}){auto p=box(5,4,3);p.spatial.geometric_multigrid=true;p.steps=n;p.dt_s=.1/n;p.energy_limit_J=1e-10;
  for(unsigned i=0;i<p.initial_temperature_K.size();++i){unsigned x=i%5,y=(i/5)%4,z=i/20;p.initial_temperature_K[i]+=std::cos(3.141592653589793*(x+.5)/5)*std::cos(3.141592653589793*(y+.5)/4)*std::cos(3.141592653589793*(z+.5)/3);}
  if(!run(p,1,method,.1))return 3;
 }
 // Heterogeneous nonuniform Cartesian coupon with mixed thermal boundaries.
 for(unsigned variant:{2,3})for(unsigned n:variant==2?std::vector<unsigned>{8,16,32,64}:std::vector<unsigned>{5,10,20})for(unsigned method:{0,1,2}){
  auto p=box(3,2,2);p.spatial.width_m=1.2;p.spatial.height_m=.8;p.spatial.depth_m=.5;
  p.spatial.axis_faces_m={std::vector<double>{0.,.2,.7,1.2},std::vector<double>{0.,.3,.8},std::vector<double>{0.,.2,.5}};
  p.steps=n;p.dt_s=.4/n;p.energy_limit_J=1e-9;p.spatial.source_W_m3.resize(12);
  for(unsigned i=0;i<12;++i){p.spatial.conductivity_W_m_K[i]=1+.2*(i%5);p.volumetric_capacity_J_m3_K[i]=2+.3*(i%4);p.spatial.source_W_m3[i]=.1*(static_cast<int>(i%4)-1);p.initial_temperature_K[i]=300.+.2*(static_cast<int>(i%5)-2);}
  p.spatial.boundary[0]={HeatBoundaryKind::Temperature,[](double,double,double){return 301.;},0};
  p.spatial.boundary[1]={HeatBoundaryKind::Convection,[](double,double,double){return 299.;},2.};
  p.spatial.boundary[2]={HeatBoundaryKind::OutwardFlux,[](double,double,double){return -.4;},0};
  if(variant==3){p.source_schedule={{0.,1.},{.13,3.},{.27,.5}};p.face_outward_flux_schedule[2]={{0.,1.},{.09,2.},{.31,.25}};}
  if(!run(p,variant,method,.4))return 3;
 }
 std::cout<<id<<" native SDIRK2/BE/CN cases\n";
}
