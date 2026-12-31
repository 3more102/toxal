#include "../../../tests/radiative_steady_heat_2d_fixture.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <algorithm>
using namespace radiative_fixture;
using Clock=std::chrono::steady_clock;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path out=argv[1];std::filesystem::create_directories(out);
 std::ofstream s(out/"summary.csv"),cs(out/"cells.csv"),bs(out/"boundaries.csv"),fs(out/"faces.csv"),xs(out/"flux.csv"),hs(out/"history.csv"),ts(out/"timing.csv"),fail(out/"failures.csv");
 for(auto*a:{&s,&cs,&bs,&fs,&xs,&hs,&ts,&fail})*a<<std::setprecision(17);
 s<<"case,kind,nx,ny,width,height,depth,status,steps,generated,outward,balance,max_cell\n";
 cs<<"case,cell,k,source,initial,T\n";bs<<"case,side,type,value,film,eps,air,rad\n";
 fs<<"case,side,index,cell,Tcell,Tsurface,area,qcond,qconv,qrad,qtotal,defect,tangent,face_iter\n";
 xs<<"case,axis,index,heat\n";hs<<"case,step,norm,max,limit,step_length,linear_iterations\n";
 ts<<"case,seconds\n";fail<<"case,status,field_size,face_size,history_size\n";
 unsigned id=0;
 for(int kind=0;kind<7;++kind)for(unsigned n:{4,16,32,64,128}){
  if(kind!=6&&n>32)continue;
  unsigned ny=kind==6?std::max(2U,n/2):2;
  auto f=fixture(n,ny,kind);auto start=Clock::now();
  auto r=solve_radiative_steady_heat_2d(f.p,f.law,f.initial,options());ts<<id<<','<<std::chrono::duration<double>(Clock::now()-start).count()<<'\n';
  if(r.status!=RadiativeSteadyHeat2DStatus::Converged)throw std::runtime_error("expected qualifying radiative case: "+r.diagnostic);
  const auto&p=f.p;
  s<<id<<','<<kind<<','<<n<<','<<ny<<','<<p.width_m<<','<<p.height_m<<','<<p.depth_m<<','<<int(r.status)<<','<<r.history.size()-1<<','<<r.generated_heat_W<<','<<r.outward_heat_W<<','<<r.signed_balance_defect_W<<','<<r.max_cell_balance_defect_W<<'\n';
  for(size_t j=0;j<r.temperature_K.size();++j)cs<<id<<','<<j<<','<<p.conductivity_W_m_K[j]<<','<<p.source_W_m3[j]<<','<<f.initial[j]<<','<<r.temperature_K[j]<<'\n';
  for(size_t j=0;j<4;++j){
   if(f.law[j]){auto a=*f.law[j];bs<<id<<','<<j<<",3,0,"<<a.film_W_m2_K<<','<<a.emissivity<<','<<a.convection_ambient_K<<','<<a.radiation_ambient_K<<'\n';}
   else{auto a=p.boundary[j];bs<<id<<','<<j<<','<<int(a.kind)<<','<<(a.value?a.value(0,0):0.)<<','<<a.film_W_m2_K<<",0,0,0\n";}
  }
  for(auto a:r.nonlinear_faces)fs<<id<<','<<a.side<<','<<a.face_index<<','<<a.cell<<','<<a.cell_temperature_K<<','<<a.surface_temperature_K<<','<<a.area_m2<<','<<a.outward_conductive_W<<','<<a.outward_convective_W<<','<<a.outward_radiative_W<<','<<a.outward_total_W<<','<<a.surface_balance_defect_W<<','<<a.tangent_W_K<<','<<a.face_iterations<<'\n';
  for(int axis=0;axis<2;++axis){const auto&q=axis?r.y_face_heat_W:r.x_face_heat_W;for(size_t i=0;i<q.size();++i)xs<<id<<','<<axis<<','<<i<<','<<q[i]<<'\n';}
  for(size_t i=0;i<r.history.size();++i){auto a=r.history[i];hs<<id<<','<<i<<','<<a.residual_l2_W<<','<<a.max_cell_residual_W<<','<<a.residual_limit_W<<','<<a.accepted_step<<','<<a.linear_iterations<<'\n';}
  ++id;
 }
 for(int kind=0;kind<4;++kind){
   auto f=fixture(6,4,6);auto o=options();
   if(kind==0)o.maximum_newton_steps=0;
   if(kind==1)o.maximum_face_iterations=1;
   if(kind==2){o.maximum_temperature_K=430.;std::fill(f.p.source_W_m3.begin(),f.p.source_W_m3.end(),1e10);}
   if(kind==3){std::fill(f.p.conductivity_W_m_K.begin(),f.p.conductivity_W_m_K.end(),1e15);o.absolute_face_residual_W=1e-20;o.relative_face_residual=0;}
   auto r=solve_radiative_steady_heat_2d(f.p,f.law,f.initial,o);
   fail<<kind<<','<<int(r.status)<<','<<r.temperature_K.size()<<','<<r.nonlinear_faces.size()<<','<<r.history.size()<<'\n';
   if(r.status==RadiativeSteadyHeat2DStatus::Converged||!r.temperature_K.empty())throw std::runtime_error("failure variant was not fail closed");
 }
 std::cout<<id<<" qualified radiative fixtures and 4 failure controls\n";
}
